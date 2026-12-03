"""Summary tables of results.csv (from benchmark.py).

    uv run --no-project --with pandas python tools/decon_benchmark/analyze.py [results.csv]
"""

import sys
from pathlib import Path

import pandas as pd

pd.set_option("display.width", 250)
pd.set_option("display.max_rows", 500)
f = Path(sys.argv[1]) if len(sys.argv) > 1 else Path(__file__).parent / "results.csv"
d = pd.read_csv(f)
d = d[d.psf != "matched"].copy()
keys = ["modality", "snr", "dimension", "dz_um", "px_nm"]
pairs = [c for c in d.columns if c.startswith("pair_")]

# mean over the seeds for every variant
m = d.groupby(keys + ["kind", "iterations", "size"])[["best_f1", "f1_at_8", *pairs]].mean().reset_index()


def best_size(g):  # per variant the foci size that works best (a user would set the size once)
    return g.loc[g.best_f1.idxmax()]


v = m.groupby(keys + ["kind", "iterations"]).apply(best_size, include_groups=False).reset_index()
raw = v[v.kind == "raw"].set_index(keys)
out = raw[["best_f1"]].rename(columns={"best_f1": "raw"})
for n in (10, 20, 40, 80):
    out[f"it{n}"] = v[(v.kind == "decon") & (v.iterations == n)].set_index(keys).best_f1
out["gain_best"] = out[[f"it{n}" for n in (10, 20, 40, 80)]].max(axis=1) - out.raw
print("Best F1 (threshold chosen per condition), mean over seeds; deconvolved by number of iterations\n")
print(out.round(3).to_string())

print("\nF1 at the default threshold (8 × noise), best foci size\n")
o8 = raw[["f1_at_8"]].rename(columns={"f1_at_8": "raw"})
for n in (10, 20, 40, 80):
    o8[f"it{n}"] = v[(v.kind == "decon") & (v.iterations == n)].set_index(keys).f1_at_8
print(o8.round(3).to_string())

print("\nPairs found as two foci (3D, dz 0.3 µm), raw vs 40 iterations\n")
p = v[(v.dimension == "3D") & (v.dz_um == 0.3) & ((v.kind == "raw") | (v.iterations == 40))]
print(p.pivot_table(index=["modality", "snr", "px_nm"], columns="kind", values=pairs).round(2).to_string())

dm = pd.read_csv(f)
dm = dm[(dm.px_nm == 97.5) & (dm.dz_um == 0.3)]
if (dm.psf == "matched").any():
    print("\nPSF from the metadata (ideal) vs the PSF with the true aberration (matched), 97.5 nm, dz 0.3, best size\n")
    g = dm.groupby(["modality", "snr", "dimension", "psf", "iterations", "size"]).best_f1.mean().reset_index()
    g = g.groupby(["modality", "snr", "dimension", "psf", "iterations"]).best_f1.max().unstack("iterations")
    print(g.round(3).to_string())
