import numpy as np
import pandas as pd

from foci_analyzer import columnar


def test_pack_unpack_round_trip():
    df = pd.DataFrame({
        "cell": np.arange(5, dtype=np.int64),
        "area": [1.5, np.nan, 3.0, 4.25, 5.0],
        "condition": ["a", "b", None, "a", "b"],
        "edge": [True, False, True, False, False],
        "big": [0, 2**40, 1, 2, 3],
    })
    out = columnar.unpack(columnar.pack({"cells": df, "foci": None}))
    got = out["cells"]
    assert list(got["cell"]) == list(range(5))
    assert np.isnan(got["area"][1]) and got["area"][3] == 4.25
    cond = got["condition"]
    assert pd.isna(cond[2]) and [cond[i] for i in (0, 1, 3, 4)] == ["a", "b", "a", "b"]
    assert list(got["edge"]) == [1, 0, 1, 0, 0]
    assert list(got["big"]) == [0, 2**40, 1, 2, 3]
    assert out.get("foci") is None


def test_pack_empty_table():
    out = columnar.unpack(columnar.pack({"cells": pd.DataFrame({"a": []})}))
    assert len(out["cells"]["a"]) == 0
