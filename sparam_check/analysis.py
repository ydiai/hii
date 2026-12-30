"""Mixed-mode conversion, limit check, TDR and eye diagram."""
import numpy as np
import skrf as rf

# rows: d1, d2, c1, c2   columns: P_in, N_in, P_out, N_out
M = np.array([[1, -1, 0, 0],
              [0, 0, 1, -1],
              [1, 1, 0, 0],
              [0, 0, 1, 1]]) / np.sqrt(2)

PORT_ORDERS = {
    "12_34": [0, 1, 2, 3],  # file ports: 1=P_in 2=N_in 3=P_out 4=N_out
    "13_24": [0, 2, 1, 3],  # file ports: 1=P_in 2=P_out 3=N_in 4=N_out
}


def load(path, port_order="12_34"):
    """Read a .s4p file and return (freq_hz, mixed-mode S, z_diff)."""
    net = rf.Network(str(path))
    if net.nports != 4:
        raise ValueError(f"{path}: need a 4-port file, got {net.nports} ports")
    idx = PORT_ORDERS[port_order]
    s = net.s[:, idx][:, :, idx]
    return net.f, M @ s @ M.T, 2 * float(net.z0[0, 0].real)


def terms(smm):
    return {"SDD11": smm[:, 0, 0], "SDD21": smm[:, 1, 0], "SCD21": smm[:, 3, 0]}


def db(x):
    return 20 * np.log10(np.maximum(np.abs(x), 1e-12))


def check(f, smm, limits):
    """Compare each term with its piecewise-linear mask (dB vs GHz).

    Margin is positive when the channel passes.
    """
    t = terms(smm)
    results = []
    for name, rule in limits.items():
        pts = np.array(rule["points"], dtype=float)
        fg = f / 1e9
        sel = (fg >= pts[0, 0]) & (fg <= pts[-1, 0])
        if not sel.any() or fg[-1] < pts[-1, 0]:
            raise ValueError(f"{name}: data does not cover {pts[0,0]}-{pts[-1,0]} GHz")
        mask = np.interp(fg[sel], pts[:, 0], pts[:, 1])
        value = db(t[name][sel])
        if rule["type"] == "min":
            margin = value - mask
        elif rule["type"] == "max":
            margin = mask - value
        else:
            raise ValueError(f"{name}: type must be 'min' or 'max'")
        worst = int(np.argmin(margin))
        results.append({"name": name, "margin_db": float(margin[worst]),
                        "freq_ghz": float(fg[sel][worst]),
                        "passed": bool(margin[worst] >= 0)})
    return results


def _uniform(f, h):
    """Resample onto 0, df, 2df ... fmax (DC extrapolated from the first points)."""
    df = np.median(np.diff(f))
    grid = np.arange(0, f[-1] + df / 2, df)
    out = np.interp(grid, f, h.real) + 1j * np.interp(grid, f, h.imag)
    out[0] = out[0].real
    return grid, out


def tdr(f, smm, z_diff):
    """Differential impedance vs time from the SDD11 step response."""
    grid, h = _uniform(f, terms(smm)["SDD11"])
    window = np.cos(0.5 * np.pi * grid / grid[-1]) ** 2
    n = 8 * (len(grid) - 1)  # zero padding
    impulse = np.fft.irfft(h * window, n)
    impulse = np.roll(impulse, n // 8)  # keep the edge around t=0
    rho = np.clip(np.cumsum(impulse), -0.95, 0.95)
    dt = 1 / (n * (grid[1] - grid[0]))
    t = (np.arange(n) - n // 8) * dt
    return t, z_diff * (1 + rho) / (1 - rho)


def eye(f, smm, rate_gbps, samples=32, bits=4000, seed=1):
    """NRZ eye through SDD21, no TX/RX equalisation. Returns 2-UI traces."""
    ui = 1 / (rate_gbps * 1e9)
    fs = samples / ui
    rng = np.random.default_rng(seed)
    x = np.repeat(rng.integers(0, 2, bits) * 2.0 - 1.0, samples)
    grid, h = _uniform(f, terms(smm)["SDD21"])
    fx = np.fft.rfftfreq(len(x), 1 / fs)
    hx = np.interp(fx, grid, np.abs(h), right=0) * np.exp(
        1j * np.interp(fx, grid, np.unwrap(np.angle(h))))
    y = np.fft.irfft(np.fft.rfft(x) * hx, len(x))
    # align to the channel delay using cross-correlation with the input
    lag = int(np.argmax(np.fft.irfft(np.fft.rfft(y) * np.conj(np.fft.rfft(x)), len(x))))
    y = np.roll(y, -lag)
    span = 2 * samples
    start = 100 * samples + samples // 2
    traces = y[start:start + ((len(y) - start - 100 * samples) // span) * span]
    return traces.reshape(-1, span)


def eye_height(traces):
    """Vertical opening at the best sampling phase (input swing is 2.0)."""
    samples = traces.shape[1] // 2
    best = -np.inf
    for i in range(samples):
        col = traces[:, i]
        hi, lo = col[col > 0], col[col <= 0]
        if len(hi) and len(lo):
            best = max(best, hi.min() - lo.max())
    return float(max(best, 0.0))
