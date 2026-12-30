"""Generate SYNTHETIC example channels (analytical model, not measurements).

Channel: via - 8 inch stripline - via, differential, port order 12_34.
Each via = pad capacitance plus an open stub. Back-drilling shortens the stub.
A small P/N delay mismatch creates differential-to-common mode conversion.
"""
from pathlib import Path

import numpy as np
import skrf as rf

C0 = 299_792_458.0
ER, DF = 3.7, 0.004          # laminate
LENGTH = 0.2032              # 8 inch
ZD, ZC = 87.0, 30.0          # line impedance: differential, common
C_PAD = 0.12e-12             # per leg
Z_STUB = 35.0
SKEW = 1.5e-12               # intra-pair skew, seconds
Z0_SE = 42.5                 # port reference, gives 85 ohm differential
F = np.arange(1, 4001) * 10e6  # 10 MHz .. 40 GHz


def chain(*blocks):
    out = blocks[0]
    for b in blocks[1:]:
        out = out @ b
    return out


def line(zc):
    w = 2 * np.pi * F
    alpha_c = 1.5e-5 * np.sqrt(F)                  # conductor loss, Np/m
    alpha_d = np.pi * F * np.sqrt(ER) * DF / C0    # dielectric loss, Np/m
    gl = (alpha_c + alpha_d + 1j * w * np.sqrt(ER) / C0) * LENGTH
    return np.moveaxis(np.array([[np.cosh(gl), zc * np.sinh(gl)],
                                 [np.sinh(gl) / zc, np.cosh(gl)]]), -1, 0)


def via(stub_m, mode_factor):
    """mode_factor scales a per-leg shunt admittance to the 2-port mode value."""
    w = 2 * np.pi * F
    stub = 1j * np.tan(w * np.sqrt(ER) / C0 * stub_m - 1j * 0.01) / Z_STUB
    y = (1j * w * C_PAD + stub) * mode_factor
    one, zero = np.ones_like(F), np.zeros_like(F)
    return np.moveaxis(np.array([[one, zero], [y, one]], dtype=complex), -1, 0)


def abcd_to_s(abcd, z0):
    a, b, c, d = abcd[:, 0, 0], abcd[:, 0, 1], abcd[:, 1, 0], abcd[:, 1, 1]
    den = a + b / z0 + c * z0 + d
    s = np.empty((len(F), 2, 2), dtype=complex)
    s[:, 0, 0] = (a + b / z0 - c * z0 - d) / den
    s[:, 0, 1] = 2 * (a * d - b * c) / den
    s[:, 1, 0] = 2 / den
    s[:, 1, 1] = (-a + b / z0 - c * z0 + d) / den
    return s


def channel(stub_m):
    # differential mode: series doubles, shunt halves; common mode: opposite
    dm = abcd_to_s(chain(via(stub_m, 0.5), line(ZD), via(stub_m, 0.5)), 2 * Z0_SE)
    cm = abcd_to_s(chain(via(stub_m, 2.0), line(ZC), via(stub_m, 2.0)), Z0_SE / 2)
    same, cross = (dm + cm) / 2, (cm - dm) / 2
    s = np.empty((len(F), 4, 4), dtype=complex)
    p, n = [0, 2], [1, 3]
    s[:, np.ix_(p, p)[0], np.ix_(p, p)[1]] = same
    s[:, np.ix_(n, n)[0], np.ix_(n, n)[1]] = same
    s[:, np.ix_(p, n)[0], np.ix_(p, n)[1]] = cross
    s[:, np.ix_(n, p)[0], np.ix_(n, p)[1]] = cross
    # extra delay on the N leg, split between its two ends
    d = np.ones((len(F), 4), dtype=complex)
    d[:, 1] = d[:, 3] = np.exp(-1j * np.pi * F * SKEW)
    return d[:, :, None] * s * d[:, None, :]


if __name__ == "__main__":
    out = Path(__file__).resolve().parents[1] / "data"
    out.mkdir(exist_ok=True)
    for name, stub in [("via_stub", 2.2e-3), ("backdrilled", 0.2e-3)]:
        net = rf.Network(frequency=rf.Frequency.from_f(F, unit="hz"), s=channel(stub), z0=Z0_SE)
        net.write_touchstone(filename=name, dir=str(out))
