"""Bio-Formats, in a process of its own.

This file runs with the Python of the Bio-Formats environment (`bioformats-env`: numpy, JPype and cjdk) and must not
import foci_analyzer. It reads one JSON request per line from stdin ({"op", "out", "params"}) and answers with one JSON
line; images travel as .npz files, as with model_worker.py.

`python bioformats_worker.py --setup` downloads a Java runtime and Bio-Formats into the environment (once).
"""

from __future__ import annotations

import json
import os
import sys
import urllib.request
from pathlib import Path

import numpy as np

BIOFORMATS = "8.5.0"
JAR_URL = f"https://downloads.openmicroscopy.org/bio-formats/{BIOFORMATS}/artifacts/bioformats_package.jar"
JAVA = ("temurin-jre", "21")
HOME = Path(sys.prefix)  # the environment folder
JAR = HOME / "bioformats" / f"bioformats_package-{BIOFORMATS}.jar"
JAVA_HOME_FILE = HOME / "bioformats" / "java_home.txt"
MAX_BYTES = 16 * 2**30  # larger images are refused (they would not fit in memory twice)


def setup() -> None:
    import cjdk
    JAR.parent.mkdir(parents=True, exist_ok=True)
    print(f"Java runtime ({JAVA[0]} {JAVA[1]})...", flush=True)
    home = cjdk.java_home(vendor=JAVA[0], version=JAVA[1], cache_dir=HOME / "bioformats" / "java", progress=False)
    JAVA_HOME_FILE.write_text(str(home), encoding="utf-8")
    if not JAR.is_file():
        print(f"Bio-Formats {BIOFORMATS} (54 MB)...", flush=True)
        part = JAR.with_suffix(".part")
        with urllib.request.urlopen(JAR_URL, timeout=60) as r, open(part, "wb") as f:
            while chunk := r.read(1 << 20):
                f.write(chunk)
        part.replace(JAR)
    print("Bio-Formats is ready", flush=True)


_reader = None
_jvm_started = False


def _jvm():
    global _jvm_started
    import jpype
    if not _jvm_started:
        if not JAR.is_file() or not JAVA_HOME_FILE.is_file():
            raise RuntimeError("Bio-Formats is not set up: install it again on the Preferences page")
        home = JAVA_HOME_FILE.read_text(encoding="utf-8").strip()
        os.environ["JAVA_HOME"] = home
        jvm = next((str(p) for p in (Path(home) / "bin" / "server" / "jvm.dll", Path(home) / "lib" / "server" / "libjvm.so",
                                     Path(home) / "lib" / "server" / "libjvm.dylib",
                                     Path(home) / "Contents" / "Home" / "lib" / "server" / "libjvm.dylib") if p.is_file()),
                   None) or jpype.getDefaultJVMPath()
        jpype.startJVM(jvm, "-Xmx4g", "-Djava.awt.headless=true", classpath=[str(JAR)], convertStrings=False)
        jpype.JClass("loci.common.DebugTools").setRootLevel("ERROR")
        _jvm_started = True
    return jpype


_DTYPES = {"int8": np.int8, "uint8": np.uint8, "int16": np.int16, "uint16": np.uint16, "int32": np.int32,
           "uint32": np.uint32, "float": np.float32, "double": np.float64, "bit": np.uint8}


def _open(path: str):
    """A reader on this file (kept open for the next request on the same file)."""
    global _reader
    jpype = _jvm()
    if _reader is not None and _reader[0] == path:
        return _reader[1], _reader[2]
    if _reader is not None:
        _reader[1].close()
        _reader = None
    tools = jpype.JClass("loci.formats.MetadataTools")
    meta = tools.createOMEXMLMetadata()
    reader = jpype.JClass("loci.formats.ImageReader")()
    reader.setFlattenedResolutions(False)  # the smaller levels of a pyramid are not images of their own
    reader.setMetadataStore(meta)
    reader.setId(path)
    _reader = (path, reader, meta)
    return reader, meta


def ping(p):
    return {}, {"bioformats": BIOFORMATS, "ready": JAR.is_file() and JAVA_HOME_FILE.is_file()}


def series(p):
    reader, meta = _open(p["path"])
    names = []
    for s in range(reader.getSeriesCount()):
        name = meta.getImageName(s)
        names.append(str(name) if name is not None else "")
    return {}, {"names": names, "format": str(reader.getFormat())}


def read(p):
    reader, meta = _open(p["path"])
    s = int(p.get("series", 0))
    reader.setSeries(s)
    w, h = reader.getSizeX(), reader.getSizeY()
    nz, nc, nt = reader.getSizeZ(), reader.getSizeC(), reader.getSizeT()
    k = reader.getRGBChannelCount()
    tools = _jvm().JClass("loci.formats.FormatTools")
    dtype = np.dtype(_DTYPES[str(tools.getPixelTypeString(reader.getPixelType()))])
    dtype = dtype.newbyteorder("<" if reader.isLittleEndian() else ">")
    if nt * nc * nz * h * w * dtype.itemsize > MAX_BYTES:
        raise RuntimeError(f"the image is too large to open ({nt} × {nc} × {nz} × {h} × {w} pixels)")
    arr = np.zeros((nt, nc, nz, h, w), dtype.newbyteorder("="))
    interleaved = reader.isInterleaved()
    for i in range(reader.getImageCount()):
        z, c, t = (int(v) for v in reader.getZCTCoords(i))
        buf = np.frombuffer(memoryview(reader.openBytes(i)), dtype=dtype)
        plane = buf.reshape((h, w, k) if interleaved else (k, h, w))
        for j in range(k):
            arr[t, c * k + j, z] = plane[..., j] if interleaved else plane[j]
    xml = str(meta.dumpXML())
    name = meta.getImageName(s)
    return {"img": arr}, {"xml": xml, "name": str(name) if name is not None else "", "format": str(reader.getFormat())}


OPS = {"ping": ping, "series": series, "read": read}


def main() -> None:
    # Java writes to the standard output of the process itself: the replies get a channel of their own
    reply = os.fdopen(os.dup(1), "w", encoding="utf-8")
    os.dup2(2, 1)
    sys.stdout = sys.stderr
    for line in sys.stdin:
        if not line.strip():
            continue
        req = json.loads(line)
        try:
            out, info = OPS[req["op"]](req.get("params") or {})
            if out:
                np.savez(req["out"], **out)
            answer = {"ok": True, "info": info}
        except Exception as e:  # noqa: BLE001  every failure goes back to the program as a message
            answer = {"ok": False, "error": f"{type(e).__name__}: {e}"}
        reply.write(json.dumps(answer) + "\n")
        reply.flush()


if __name__ == "__main__":
    if "--setup" in sys.argv:
        setup()
    else:
        main()
