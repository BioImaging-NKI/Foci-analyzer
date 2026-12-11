"""Tables for the Results page as columns of raw numbers (one binary answer), instead of JSON.

The tables of a time-lapse are large (hundreds of thousands of foci): as JSON they took seconds to make, send and
read. Here every column is an array the browser uses as it is (Float64Array, Int32Array); a text column is sent as
its distinct values with a number per row.

Layout: 4 bytes (little-endian) the length of the header, the header (JSON, UTF-8), then the columns, each starting
at a multiple of 8 bytes (offsets count from the first column, which starts at the first multiple of 8 after the
header). Header: {"tables": {name: {"n": rows, "columns": [{"name", "type", "offset", "values"}]}}};
type "f8" (float64, NaN = empty), "i4" (int32), or "cat" (int32 codes into "values"; -1 = empty).
"""

from __future__ import annotations

import json
import struct

import numpy as np
import pandas as pd

INT32 = (np.iinfo(np.int32).min, np.iinfo(np.int32).max)


def _column(s: pd.Series) -> tuple[str, np.ndarray, list | None]:
    if s.dtype == bool:
        return "i4", s.to_numpy(np.int32), None
    if pd.api.types.is_integer_dtype(s.dtype) and not s.isna().any():
        v = s.to_numpy()
        if len(v) == 0 or (v.min() >= INT32[0] and v.max() <= INT32[1]):
            return "i4", v.astype(np.int32), None
        return "f8", v.astype(np.float64), None
    if pd.api.types.is_numeric_dtype(s.dtype):
        return "f8", s.to_numpy(np.float64, na_value=np.nan), None
    codes, uniques = pd.factorize(s, use_na_sentinel=True)
    values = [v.item() if isinstance(v, np.generic) else v for v in uniques.tolist()]
    values = [None if isinstance(v, float) and not np.isfinite(v) else v for v in values]
    return "cat", codes.astype(np.int32), values


def pack(tables: dict[str, pd.DataFrame | None]) -> bytes:
    head: dict = {"tables": {}}
    parts: list[tuple[int, bytes]] = []
    offset = 0  # from the start of the first column
    for name, df in tables.items():
        if df is None or not len(df.columns):
            continue
        cols = []
        for col in df.columns:
            kind, arr, values = _column(df[col])
            data = np.ascontiguousarray(arr).astype(arr.dtype.newbyteorder("<"), copy=False).tobytes()
            entry = {"name": str(col), "type": kind, "offset": offset}
            if values is not None:
                entry["values"] = values
            cols.append(entry)
            parts.append((offset, data))
            offset += (len(data) + 7) // 8 * 8
        head["tables"][name] = {"n": len(df), "columns": cols}
    raw = json.dumps(head, allow_nan=False, default=str).encode()
    start = base(len(raw))
    out = bytearray(struct.pack("<I", len(raw)) + raw)
    for off, data in parts:
        out += b"\0" * (start + off - len(out))
        out += data
    return bytes(out)


def base(header_length: int) -> int:
    """Where the columns start: after the 4 length bytes and the header, at a multiple of 8."""
    return (4 + header_length + 7) // 8 * 8


def unpack(blob: bytes) -> dict[str, pd.DataFrame]:
    """The tables back (for tests, and as the description of the format)."""
    (n,) = struct.unpack_from("<I", blob)
    head = json.loads(blob[4:4 + n].decode())
    start, out = base(n), {}
    for name, t in head["tables"].items():
        data = {}
        for c in t["columns"]:
            if c["type"] == "f8":
                data[c["name"]] = np.frombuffer(blob, "<f8", t["n"], start + c["offset"])
            else:
                codes = np.frombuffer(blob, "<i4", t["n"], start + c["offset"])
                if c["type"] == "i4":
                    data[c["name"]] = codes
                else:
                    vals = np.array(c["values"] + [None], dtype=object)
                    data[c["name"]] = vals[codes]  # -1: the None at the end
        out[name] = pd.DataFrame(data)
    return out
