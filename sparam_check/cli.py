import argparse
import json
import sys
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

from . import analysis as an


def plot(out, data, limits, rate):
    fig, ax = plt.subplots(2, 3, figsize=(16, 8.5))
    for a, name in zip(ax[0], ["SDD21", "SDD11", "SCD21"]):
        for label, f, smm, _ in data:
            a.plot(f / 1e9, an.db(an.terms(smm)[name]), label=label, lw=1.2)
        if name in limits:
            p = np.array(limits[name]["points"])
            a.plot(p[:, 0], p[:, 1], "k--", label="limit")
        a.set(title=name, xlabel="GHz", ylabel="dB", ylim=(-60, 2))
        a.grid(alpha=.3)
        a.legend(fontsize=8)
    for label, f, smm, z in data:
        t, imp = an.tdr(f, smm, z)
        ax[1, 0].plot(t * 1e9, imp, label=label, lw=1.2)
    ax[1, 0].set(title="TDR (differential)", xlabel="ns (round trip)",
                 ylabel="ohm", xlim=(-0.1, 3.2), ylim=(50, 110))
    ax[1, 0].grid(alpha=.3)
    ax[1, 0].legend(fontsize=8)
    for a, (label, f, smm, _) in zip(ax[1, 1:], data[:2]):
        tr = an.eye(f, smm, rate)
        x = np.arange(tr.shape[1]) / (tr.shape[1] / 2)
        a.plot(x, tr[:300].T, color="C0", alpha=.08, lw=.8)
        a.set(title=f"Eye {rate:g} Gb/s, no EQ: {label}", xlabel="UI")
    for a in ax[1, 1 + len(data):]:
        a.axis("off")
    fig.tight_layout()
    fig.savefig(out / "report.png", dpi=110)
    plt.close(fig)


def main(argv=None):
    p = argparse.ArgumentParser(prog="sparam-check",
                                description="Check 4-port differential S-parameters.")
    p.add_argument("files", nargs="+", help=".s4p files")
    p.add_argument("--limits", default="limits.json")
    p.add_argument("--port-order", choices=an.PORT_ORDERS, default="12_34")
    p.add_argument("--rate", type=float, default=32.0, help="NRZ Gb/s for eye diagram")
    p.add_argument("--out", default="out")
    args = p.parse_args(argv)

    limits = json.loads(Path(args.limits).read_text(encoding="utf-8"))["terms"]
    out = Path(args.out)
    out.mkdir(parents=True, exist_ok=True)

    data, rows, all_passed = [], [], True
    for path in args.files:
        f, smm, z = an.load(path, args.port_order)
        label = Path(path).stem
        data.append((label, f, smm, z))
        height = an.eye_height(an.eye(f, smm, args.rate))
        for r in an.check(f, smm, limits):
            all_passed &= r["passed"]
            verdict = "PASS" if r["passed"] else "FAIL"
            rows.append(f"| {label} | {r['name']} | {r['margin_db']:+.2f} | "
                        f"{r['freq_ghz']:.2f} | {verdict} |")
        rows.append(f"| {label} | eye height (of 2.0) | {height:.3f} | - | info |")

    report = "\n".join(["# S-parameter report", "",
                        "| file | item | worst margin (dB) / value | at GHz | result |",
                        "|---|---|---|---|---|", *rows, "", "![plots](report.png)", ""])
    (out / "report.md").write_text(report, encoding="utf-8")
    plot(out, data, limits, args.rate)
    print(report)
    return 0 if all_passed else 1


if __name__ == "__main__":
    sys.exit(main())
