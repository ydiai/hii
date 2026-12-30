import json
from pathlib import Path

import numpy as np
import skrf as rf

from sparam_check import analysis as an

ROOT = Path(__file__).resolve().parents[1]
LIMITS = json.loads((ROOT / "limits.json").read_text())["terms"]


def test_ideal_thru(tmp_path):
    s = np.zeros((3, 4, 4), dtype=complex)
    for a, b in [(0, 2), (1, 3)]:
        s[:, a, b] = s[:, b, a] = 1
    f = rf.Frequency.from_f([1e9, 2e9, 3e9], unit="hz")
    rf.Network(frequency=f, s=s, z0=42.5).write_touchstone("thru", dir=str(tmp_path))
    _, smm, z = an.load(tmp_path / "thru.s4p")
    assert z == 85
    assert np.allclose(smm[:, 1, 0], 1)  # SDD21
    assert np.allclose(smm[:, 3, 0], 0)  # SCD21


def test_margin_sign():
    f = np.linspace(1e9, 2e9, 11)
    smm = np.zeros((11, 4, 4), dtype=complex)
    smm[:, 1, 0] = 10 ** (-3 / 20)
    rule = {"SDD21": {"type": "min", "points": [[1, -4], [2, -4]]}}
    result = an.check(f, smm, rule)[0]
    assert result["passed"] and np.isclose(result["margin_db"], 1)


def test_tdr_flat_reflection():
    f = np.arange(1, 2001) * 10e6
    smm = np.zeros((len(f), 4, 4), dtype=complex)
    smm[:, 0, 0] = 0.1
    t, z = an.tdr(f, smm, 85.0)
    assert np.isclose(np.interp(1e-9, t, z), 85 * 1.1 / 0.9, rtol=0.02)


def results(name):
    f, smm, _ = an.load(ROOT / "data" / f"{name}.s4p")
    return {r["name"]: r["passed"] for r in an.check(f, smm, LIMITS)}


def test_examples():
    assert all(results("backdrilled").values())
    bad = results("via_stub")
    assert not bad["SDD21"] and not bad["SDD11"]
