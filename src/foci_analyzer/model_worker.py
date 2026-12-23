"""The neural networks, in a process of their own.

This file runs with the Python of the networks environment (`python -u model_worker.py`) and must not import
foci_analyzer: that environment only has numpy and the networks. It reads one JSON request per line from
stdin ({"op", "in", "out", "params"}; arrays travel as .npz files, or on Windows through shared memory: "shared")
and answers with one JSON line. Models stay
loaded between requests, which is what makes the preview usable.
"""

from __future__ import annotations

import json
import sys

import numpy as np
import shared_arrays

_reply = sys.stdout
sys.stdout = sys.stderr  # the libraries print progress; keep the reply channel clean
_last_progress = 0.0


def _progress(done, total, text=""):
    """How far the request is, for the status bar: a line {"progress": [done, total], "text": ...} before the
    answer (at most about 3 a second)."""
    import time
    global _last_progress
    now = time.monotonic()
    if done < total and now - _last_progress < 0.3:
        return
    _last_progress = now
    _reply.write(json.dumps({"progress": [int(done), int(total)], "text": text}) + "\n")
    _reply.flush()


class _CellposeProgress:
    """Reports how far Cellpose is, while it runs: its network goes over the planes in batches (in 3D three
    times: YX, ZY and ZX planes), then it finds the objects. Done by wrapping run_net and trange of cellpose.core
    for the duration of one call."""

    def __init__(self, passes):
        self.passes, self.n = passes, 0

    def __enter__(self):
        import cellpose.core as cc
        import cellpose.models as cm
        self.saved = (cc.run_net, cm.run_net, cc.trange)
        run_net, trange = cc.run_net, cc.trange

        def counted(*a, **k):
            self.n += 1
            out = run_net(*a, **k)
            if self.n >= self.passes:
                _progress(1, 1, "finding the objects")
            return out

        def steps(n, *a, **k):
            for i, v in enumerate(trange(n, *a, **k)):
                p = min(self.n, self.passes)
                text = f"network, pass {p} of {self.passes}" if self.passes > 1 else "network"
                _progress(1000 * (p - 1 + i / max(n, 1)) / self.passes, 1000, text)
                yield v

        cc.run_net = cm.run_net = counted
        cc.trange = steps
        return self

    def __exit__(self, *exc):
        import cellpose.core as cc
        import cellpose.models as cm
        cc.run_net, cm.run_net, cc.trange = self.saved
_models: dict = {}


def _device() -> str:
    import torch
    if torch.cuda.is_available():
        return "cuda"
    mps = getattr(torch.backends, "mps", None)
    return "mps" if mps is not None and mps.is_available() else "cpu"  # mps: the graphics chip of Apple Silicon


def _version(name: str):
    try:
        from importlib.metadata import version
        return version(name)
    except Exception:  # noqa: BLE001
        return None


def ping(arrays, p):
    out = {k: _version(k) for k in ("torch", "cellpose", "stardist", "instanseg-torch", "spotiflow", "trackastra")}
    out["tensorflow"] = next(filter(None, map(_version, ("tensorflow", "tensorflow-cpu", "tensorflow-intel"))), None)
    out["python_version"] = sys.version.split()[0]
    try:
        out["device"] = _device()
        import torch
        out["cuda"] = torch.version.cuda  # the CUDA PyTorch was built for; None: a build for the CPU processor only
        if out["device"] == "cuda":
            import torch
            out["gpu"] = torch.cuda.get_device_name(0)
            out["gpu_memory"] = round(torch.cuda.get_device_properties(0).total_memory / 2**30, 1)
    except Exception:  # noqa: BLE001
        out["device"] = None
    return {}, out


def warm(arrays, p):
    """Import the libraries (the slow part of the first use) before the user asks for them."""
    import importlib

    import torch
    if torch.cuda.is_available():
        torch.zeros(1, device="cuda")
    names = {"cellpose": "cellpose.models", "instanseg": "instanseg", "stardist": "stardist.models",
             "spotiflow": "spotiflow.model", "trackastra": "trackastra.model"}
    for op in p.get("ops", []):
        try:
            importlib.import_module(names[op])
        except Exception:  # noqa: BLE001, S110  the real call reports what is missing
            pass
    return {}, {}


# ---------------------------------------------------------------- segmentation
def cellpose(arrays, p):
    from cellpose import models
    major = int((_version("cellpose") or "3").split(".")[0])
    gpu = _device() != "cpu"
    img, second = arrays["img"], arrays.get("second")
    if p.get("model") in ("cpsam_v2", "cpdino-vitb") and major < 4:
        raise ValueError(f"the model {p['model']} needs Cellpose 4; this environment has Cellpose {_version('cellpose')}")
    name = p.get("model") or ("cpsam" if major >= 4 else ("nuclei" if second is None and p.get("nuclei") else "cyto3"))
    auto = major < 4 and not p.get("diameter") and name in ("nuclei", "cyto3", "cyto2", "cyto")
    key = ("cellpose", name, auto)
    if key not in _models:
        if major >= 4:
            # on the graphics chip of a Mac (MPS) in 32 bits: with its 16-bit default Cellpose 4 found nothing there
            import inspect
            exact = {"use_bfloat16": False} if _device() == "mps" and "use_bfloat16" in inspect.signature(models.CellposeModel).parameters else {}
            _models[key] = models.CellposeModel(gpu=gpu, **exact) if name == "cpsam" else models.CellposeModel(gpu=gpu, pretrained_model=name, **exact)
        elif auto:
            _models[key] = models.Cellpose(gpu=gpu, model_type=name)  # with the size model: finds the diameter
        elif name in ("nuclei", "cyto3", "cyto2", "cyto"):
            _models[key] = models.CellposeModel(gpu=gpu, model_type=name)
        else:
            _models[key] = models.CellposeModel(gpu=gpu, pretrained_model=name)
    model = _models[key]
    three_d = img.shape[0] > 1
    x = img if three_d else img[0]
    kw = {"diameter": p.get("diameter") or None, "cellprob_threshold": float(p.get("cellprob", 0.0)),
          "flow_threshold": float(p.get("flow", 0.4)), "batch_size": 32}
    if second is not None:
        s = second if three_d else second[0]
        x = np.stack([x, s], axis=1 if three_d else 0)  # Z, C, Y, X or C, Y, X
        kw["channel_axis"] = 1 if three_d else 0
        if major < 4:
            kw["channels"] = [1, 2]
    elif major < 4:
        kw.update(channels=[0, 0])
    if three_d and img.shape[0] >= 20:
        kw.update(do_3D=True, z_axis=0, anisotropy=float(p.get("anisotropy", 1.0)))
    elif three_d:
        # a thin stack: every slice in 2D and the slices linked by overlap, which is much faster and does
        # not split nuclei the way the full 3D mode does with few slices
        kw.update(do_3D=False, z_axis=0, stitch_threshold=0.4)
    if three_d and auto:
        # The size model works on one plane: the diameter comes from the max projection. Left to Cellpose, a 3D
        # stack got the diameter of one slice: 4.2 µm for nuclei of 8 to 15 µm (34 slices of widefield at 0.1 µm),
        # and the nuclei fell apart.
        size_kw = {"channels": kw["channels"]}
        if second is not None:
            size_kw["channel_axis"] = 0
        kw["diameter"] = float(model.sz.eval(x.max(0), **size_kw)[0])
        model = model.cp
    try:
        with _CellposeProgress(3 if kw.get("do_3D") else 1):
            out = model.eval(x, **kw)
    except (ImportError, AttributeError):  # another Cellpose: without the progress
        out = model.eval(x, **kw)
    masks, found = out[0], None
    if auto:  # the diameter the size model found (px), for the user to see
        found = kw["diameter"] if kw.get("diameter") else float(np.ravel(out[3])[0]) if len(out) > 3 else None
    return {"labels": np.asarray(masks).reshape(img.shape).astype(np.int32)}, {"model": name, "diameter": found}


def stardist(arrays, p):
    from csbdeep.utils import normalize
    from skimage.transform import rescale, resize
    from stardist.models import StarDist2D
    name = p.get("model") or "2D_versatile_fluo"
    if ("stardist", name) not in _models:
        import os
        if os.path.isdir(name):  # a model of your own: its folder
            model = StarDist2D(None, name=os.path.basename(os.path.normpath(name)), basedir=os.path.dirname(os.path.normpath(name)))
        else:
            try:
                model = StarDist2D.from_pretrained(name)
            except OSError:  # Windows without the right to make symbolic links: use the unpacked folder itself
                base = os.path.join(os.path.expanduser("~"), ".keras", "models", "StarDist2D", name)
                model = StarDist2D(None, name=f"{name}_extracted", basedir=base)
        _models[("stardist", name)] = model
    model = _models[("stardist", name)]
    img = arrays["img"]
    scale = min(1.0, 40.0 / p["diameter"]) if p.get("diameter") else 1.0  # the model likes nuclei of about 40 px
    out = np.zeros(img.shape, np.int32)
    for z, plane in enumerate(img):
        if len(img) > 1:
            _progress(z, len(img), f"slice {z + 1} of {len(img)}")
        x = normalize(rescale(plane.astype(np.float32), scale, order=1) if scale != 1 else plane, 1, 99.8)
        lab, _ = model.predict_instances(x, prob_thresh=float(p.get("prob", 0.5)))
        out[z] = resize(lab, plane.shape, order=0, preserve_range=True, anti_aliasing=False) if scale != 1 else lab
    return {"labels": out}, {"model": name}


def instanseg(arrays, p):
    from instanseg import InstanSeg
    name = p.get("model") or "fluorescence_nuclei_and_cells"
    if ("instanseg", name) not in _models:
        _models[("instanseg", name)] = InstanSeg(name, verbosity=0)
    model = _models[("instanseg", name)]
    img, second = arrays["img"], arrays.get("second")
    out = np.zeros(img.shape, np.int32)
    for z in range(img.shape[0]):
        if img.shape[0] > 1:
            _progress(z, img.shape[0], f"slice {z + 1} of {img.shape[0]}")
        planes = [img[z]] if second is None else [second[z], img[z]]  # nuclei first, then the cell channel
        x = np.stack(planes).astype(np.float32)
        lab, _ = model.eval_small_image(x, pixel_size=p.get("pixel_size"), target="cells" if second is not None or p.get("cells") else "nuclei",
                                        return_image_tensor=True) if max(x.shape) <= 1024 else \
            model.eval_medium_image(x, pixel_size=p.get("pixel_size"), target="cells" if second is not None or p.get("cells") else "nuclei",
                                    return_image_tensor=True)
        out[z] = np.asarray(lab.cpu() if hasattr(lab, "cpu") else lab).squeeze().astype(np.int32)
    return {"labels": out}, {"model": name}


# ---------------------------------------------------------------- foci
def spotiflow(arrays, p):
    from spotiflow.model import Spotiflow
    name = p.get("model") or "general"
    if ("spotiflow", name) not in _models:
        import os
        _models[("spotiflow", name)] = (Spotiflow.from_folder(name) if os.path.isdir(name) else Spotiflow.from_pretrained(name))
    model = _models[("spotiflow", name)]
    img = arrays["img"].astype(np.float32)
    kw = {"prob_thresh": float(p.get("floor", 0.1)), "verbose": False, "device": _device()}
    # The spots should be about 3 px wide for the model: the image is resized here (in y and x) rather than by
    # Spotiflow's own `scale`, which refuses 3D models and accepts only 1/2, 1/3, ... of a divisible size.
    s = float(p.get("scale") or 1.0)
    work = img
    if abs(s - 1) > 0.05:
        from scipy.ndimage import zoom
        work = zoom(img, (1.0, s, s), order=1, mode="nearest")  # nearest: no black last row (rounding)
    else:
        s = 1.0
    if getattr(model.config, "is_3d", False):
        pts, details = model.predict(work, **kw)
        zyx = np.asarray(pts, float).reshape(-1, 3) / np.array([1.0, s, s])
        pos = np.clip(np.round(zyx).astype(np.int32), 0, np.array(img.shape) - 1)
    else:
        flat = img.max(0)  # a 2D model: spots from the projection, their slice from the brightest value
        pts, details = model.predict(work.max(0), **kw)
        yx = np.clip(np.round(np.asarray(pts, float).reshape(-1, 2) / s).astype(np.int32), 0, np.array(flat.shape) - 1)
        z = img[:, yx[:, 0], yx[:, 1]].argmax(0) if len(yx) else np.zeros(0, np.int64)
        pos = np.column_stack([z, yx]).astype(np.int32)
    prob = np.asarray(details.prob, np.float32).reshape(-1)
    order = np.argsort(-prob)
    return {"pos": pos[order], "prob": prob[order]}, {"model": name}


# ---------------------------------------------------------------- tracking
class _Bar:
    """Stands in for tqdm in Trackastra: its steps become progress lines (the status bar of the window)."""
    WORDS = (("normaliz", "preparing the images"), ("matching", "matching the cells"), ("feature", "measuring the cells"),
             ("predict", "predicting the links"), ("window", "predicting the links"))

    def __init__(self, iterable=None, total=None, desc="", **kw):
        self.iterable, self.n, self.desc = iterable, 0, str(desc or "")
        self.total = total if total is not None else (len(iterable) if hasattr(iterable, "__len__") else 0)

    def _say(self):
        d = self.desc.lower()
        text = next((w for k, w in self.WORDS if k in d), self.desc.lower() or "working")
        _progress(min(self.n, self.total or self.n), self.total or max(self.n, 1),
                  f"{text} ({self.n} of {self.total})" if self.total else text)

    def __iter__(self):
        for x in self.iterable:
            yield x
            self.n += 1
            self._say()

    def update(self, n=1):
        self.n += n
        self._say()

    def set_description(self, desc="", *a, **k):
        self.desc = str(desc or "")

    def set_postfix(self, *a, **k):
        pass

    def refresh(self, *a, **k):
        pass

    def close(self):
        pass

    def __enter__(self):
        return self

    def __exit__(self, *exc):
        return False


def trackastra(arrays, p):
    from trackastra.model import Trackastra
    from trackastra.tracking import graph_to_ctc
    if "trackastra" not in _models:
        _progress(0, 1, "loading the model")
        _models["trackastra"] = Trackastra.from_pretrained(p.get("model") or "general_2d", device=_device())
    imgs, masks = arrays["imgs"], arrays["masks"]
    try:
        graph = _models["trackastra"].track(imgs, masks, mode=p.get("mode", "greedy"), progbar_class=_Bar)
    except TypeError:  # an older Trackastra: without the progress
        graph = _models["trackastra"].track(imgs, masks, mode=p.get("mode", "greedy"))
    _progress(1, 1, "linking")
    graph = graph[0] if isinstance(graph, tuple) else graph  # newer versions also return the masks
    table, tracked = graph_to_ctc(graph, masks, outdir=None)
    parent = {int(r.label): int(r.parent) for r in table.itertuples()}
    rows = []
    for t in range(masks.shape[0]):
        m = masks[t] > 0
        pairs = np.unique(np.stack([masks[t][m], tracked[t][m]]), axis=1).T
        rows += [(t, int(a), int(b), parent.get(int(b), 0)) for a, b in pairs if b > 0]
    return {"links": np.array(rows, np.int32).reshape(-1, 4)}, {}


# ---------------------------------------------------------------- deconvolution
BYTES_PER_VOXEL = 46  # of the deconvolution domain: the estimates, the PSF transforms and the FFT buffers


def deconvolve(arrays, p):
    """Richardson-Lucy on the graphics card (deconvolution_core.py, next to this file). Tiles get smaller when
    the memory runs out."""
    import os

    import torch
    sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
    import deconvolution_core as dc

    device = _device()
    if device == "cuda":
        free = torch.cuda.mem_get_info()[0] if hasattr(torch.cuda, "mem_get_info") else \
            torch.cuda.get_device_properties(0).total_memory // 2
        budget = int(0.8 * free / BYTES_PER_VOXEL)
    else:
        budget = int(p.get("max_voxels") or 2**25)
    img, psf = arrays["img"], arrays["psf"]

    def report(done, total, text):
        # the graphics card runs the queued work later: wait for it, else every iteration "is done" at once and
        # the waiting comes at the end of each part
        if device == "cuda":
            torch.cuda.synchronize()
        elif device == "mps":
            torch.mps.synchronize()
        _progress(done, total, text)

    while True:
        try:
            out = dc.deconvolve(img, psf, int(p["iterations"]), float(p["background"]), dc.TorchBackend(device), budget,
                                progress=report)
            break
        except RuntimeError as e:  # out of memory (torch.cuda.OutOfMemoryError is a RuntimeError)
            if device == "mps" and "out of memory" not in str(e).lower():
                device = "cpu"  # an operation the Apple graphics chip does not have
                continue
            if "out of memory" not in str(e).lower() or budget < 2**20:
                raise
            if device == "cuda":
                torch.cuda.empty_cache()
            budget //= 2
    if device == "cuda":
        torch.cuda.empty_cache()
    return {"img": out}, {"device": device, "max_voxels": budget}


def best_iterations(arrays, p):
    """The number of Richardson-Lucy iterations for a part of an image (deconvolution_core.best_iterations)."""
    import os

    import torch
    sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
    import deconvolution_core as dc

    device = _device()
    n = int(p.get("max_iterations") or 200)

    def tick(it):
        if device == "cuda":
            torch.cuda.synchronize()
        _progress(it, n, f"iteration {it}")

    try:
        r = dc.best_iterations(arrays["img"], arrays["psf"], dc.TorchBackend(device), n, int(p.get("patience") or 30),
                               tick=tick)
    except RuntimeError as e:
        if device != "mps":
            raise
        print(f"on the CPU processor: {e}", file=sys.stderr)  # an operation the Apple graphics chip does not have
        device = "cpu"
        r = dc.best_iterations(arrays["img"], arrays["psf"], dc.TorchBackend(device), n, int(p.get("patience") or 30))
    if device == "cuda":
        torch.cuda.empty_cache()
    curve = np.array(r.pop("curve"), np.float64)
    return {"curve": curve}, {**r, "device": device}


def filters(arrays, p):
    """The filters and the extended depth of focus on the graphics card (filters_core.py, next to this file)."""
    import filters_core as fc
    import torch

    device, kind = _device(), p["kind"]
    if device == "cpu":
        raise RuntimeError("no graphics card")
    if sys.platform == "win32":
        fc.new = shared_arrays.new  # the results straight into memory the program reads
    try:
        with torch.inference_mode():
            if kind == "edf":
                best, w = fc.edf_choice(arrays["img"], device, _progress)
                return {"best": best, "w": w}, {"device": device}
            if kind == "spot":
                return {"img": fc.spot_filter(arrays["img"], p["sigma"], p["method"], device)}, {"device": device}
            if kind == "background":
                return {"img": fc.background(arrays["img"], p["sigma"], p["window"], p["bin"], device)}, {"device": device}
            if kind == "multiscale":
                return fc.multiscale_filter(arrays["img"], p["sigmas"], p["bins"], arrays.get("cells"), p["cells"], p["step"],
                                            device, _progress), {"device": device}
    finally:
        if device == "cuda":
            torch.cuda.empty_cache()  # the memory is for the networks and the deconvolution as well
    raise ValueError(f"unknown filter '{kind}'")


OPS = {"ping": ping, "warm": warm, "cellpose": cellpose, "stardist": stardist, "instanseg": instanseg, "spotiflow": spotiflow,
       "trackastra": trackastra, "deconvolve": deconvolve,
       "best_iterations": best_iterations, "filters": filters}
IN_PLACE = {"deconvolve", "filters"}  # these only read the arrays and do not keep them: no copy needed


def main():
    held = None  # the arrays of the last answer, until the other side has read it
    for line in sys.stdin:
        line = line.strip()
        if not line:
            continue
        try:
            req = json.loads(line)
            held = None
            if req["op"] == "read":  # the answer is read: nothing to say back
                continue
            if req.get("shared"):
                arrays = shared_arrays.unpack(req["shared"])
                if req["op"] not in IN_PLACE:
                    arrays = {k: v.copy() for k, v in arrays.items()}
            else:
                arrays = dict(np.load(req["in"])) if req.get("in") else {}
            try:
                out, info = OPS[req["op"]](arrays, req.get("params") or {})
            finally:
                arrays = None
            answer = {"ok": True, "info": info}
            if out and req.get("share"):
                held, answer["shared"] = shared_arrays.pack(out)  # noqa: RUF059  held on to
            elif req.get("out"):
                np.savez(req["out"], **out)
            out = None
        except BaseException as e:
            if isinstance(e, KeyboardInterrupt):
                raise
            answer = {"ok": False, "error": f"{type(e).__name__}: {e}"}
            try:
                import torch
                torch.cuda.empty_cache()
            except Exception:  # noqa: BLE001, S110
                pass
        _reply.write(json.dumps(answer) + "\n")
        _reply.flush()


if __name__ == "__main__":
    main()
