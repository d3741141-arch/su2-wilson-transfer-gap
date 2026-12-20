"""Replay the original checks and verify the manuscript's rounded rational bounds."""

import argparse
import importlib.metadata
import io
import platform
import runpy
import sys
from contextlib import redirect_stdout
from fractions import Fraction
from math import isqrt
from pathlib import Path


ORIGINAL = Path(__file__).resolve().parents[1] / "original"


def verify(name, condition):
    if not condition:
        raise ArithmeticError(f"Failed: {name}")
    print(f"OK  {name}", flush=True)


def main():
    if not __debug__:
        raise SystemExit("Run with assertions enabled. Remove -O or PYTHONOPTIMIZE.")
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--split-ratio", type=Fraction, default=Fraction(2),
        help="Width-to-height threshold for the triangle bisection (default: 2).",
    )
    args = parser.parse_args()
    if args.split_ratio <= 0:
        parser.error("--split-ratio must be positive")
    sys.path.insert(0, str(ORIGINAL))
    print(
        f"Python {platform.python_version()}; "
        f"NumPy {importlib.metadata.version('numpy')}; "
        f"SymPy {importlib.metadata.version('sympy')}",
        flush=True,
    )

    schur_log = io.StringIO()
    with redirect_stdout(schur_log):
        schur = runpy.run_path(str(ORIGINAL / "exactcheck.py"))
    print(schur_log.getvalue(), end="", flush=True)
    verify("47 Schur certificates", schur["count"] == 47)

    matrix = schur["J"]
    verify("56-port matrix size", len(matrix) == 56 and all(len(row) == 56 for row in matrix))
    verify(
        "56-port matrix symmetry and row diagonal-dominance margin 0.15214",
        all(
            all(entry == matrix[j][i] for j, entry in enumerate(row))
            and row[i] - sum(abs(entry) for j, entry in enumerate(row) if j != i) == 15214
            for i, row in enumerate(matrix)
        ),
    )
    verify(
        "triangle coefficients satisfy 0 < G < F and 2F < 1",
        0 < schur["G"] < schur["F"] < Fraction(1, 2),
    )
    verify(
        "positive factors and denominators in triangle and Schur bounds",
        0 <= schur["a"] < 1 and schur["b"] >= 0 and schur["H"] > 0
        and schur["diff"] > 0 and schur["Hi"] > schur["K"],
    )
    verify("6c + d < 0.161402", 6 * schur["c"] + schur["d"] < Fraction("0.161402"))
    verify("t_Z < 0.053678", schur["tZ"] < Fraction("0.053678"))
    verify("12-block Schur margin > 0.0068339", schur["margin12"] > Fraction("0.0068339"))
    verify("8-block Schur margin > 0.0053375", schur["margin"] > Fraction("0.0053375"))
    verify(
        "auxiliary angle and Schur root bounds used in the cell proof",
        0 <= schur["ell"] < Fraction(1, 5)
        and 0 <= schur["rho"] < 1
        and 0 <= schur["m"] < 1 and 0 <= schur["m2"] < 1
        and 5 * schur["tZ"] < 1 and 6 * schur["c"] + schur["d"] < 1,
    )
    accepted, minimum, coverage = schur["certify_triangle"](args.split_ratio)
    print(f"Triangle split ratio {args.split_ratio}; accepted boxes {accepted}", flush=True)
    verify("exact full triangle area", coverage == schur["hQ"]**2 / 4)
    verify("triangle lower bound > 0.0002162", minimum > Fraction("0.0002162"))

    print("Replaying the Wilson interval sweep", flush=True)
    wilson = runpy.run_path(str(ORIGINAL / "wil_alt.py"))
    from interval_exact import S

    beta = Fraction("0.56")
    verify("Wilson coupling beta = 14/25", wilson["B"].h == wilson["B"].l == beta * S)
    bins = len(wilson["bins"])
    verify(
        "320 bins and 51,360 unordered pairs, including the diagonal",
        bins == wilson["N"] == 320 and bins * (bins + 1) // 2 == 51_360,
    )
    verify("features through total degree 8", wilson["J"] == 8)
    worst = Fraction(wilson["worst"].h, S)
    verify("Wilson-moment envelope maximum < 0.1412606", worst < Fraction("0.1412606"))
    verify("margin to the 0.14131 comparison threshold > 0.0000494", schur["r"] - worst > Fraction("0.0000494"))

    # Outward decimal bounds for the two analytic transfer expressions.
    step = Fraction(1, 144000)  # 0.004 / 24**2
    scale = 10**30
    root_lower = Fraction(isqrt(scale**2 // 144000), scale)
    log_lower = step - step**2 / 2
    asinh_lower = root_lower - root_lower**3 / 6
    verify("basic transfer expression > 6.94442e-8", log_lower / 100 > Fraction("6.94442e-8"))
    verify("Chebyshev transfer expression > 5.27045e-5", asinh_lower / 50 > Fraction("5.27045e-5"))


if __name__ == "__main__":
    main()
