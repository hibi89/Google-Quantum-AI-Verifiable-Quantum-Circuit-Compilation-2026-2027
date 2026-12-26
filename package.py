"""Make the competition ZIP, replacing *only* the inverse square root circuit."""

import argparse
import hashlib
import sys
import zipfile
from pathlib import Path


def package(root, target):
    if not target.parent.is_dir():
        raise FileNotFoundError(target.parent)
    base = root / "sample_submission"
    ref = [base / "dqi.kmb", base / "dfthcsos" / "submission.npz"]
    angles = list((base / "dfthcsos").glob("angle_k_*.kmb"))
    if not angles or set(angles) != {
        base / "dfthcsos" / f"angle_k_{i}.kmb" for i in range(len(angles))
    }:
        raise ValueError("Incomplete set of reference angles")
    ref += sorted(angles)
    for file in ref:
        if file.stat().st_size == 0:
            raise ValueError(f"Empty: {file}")
    sys.path.insert(0, str(root / "verifiers" / "invsqrt"))
    from thin_phase import Layout, build
    from validate import validate

    metrics = validate(Layout())
    print(metrics, flush=True)
    if metrics["error_over_tol"] >= 1:
        raise ArithmeticError("Numerical tolerance not met")
    candidate = target.parent / "invsqrt.kmb"
    build().to_file(str(candidate), format="kmb")
    print("invsqrt", hashlib.sha256(candidate.read_bytes()).hexdigest(), flush=True)
    with zipfile.ZipFile(
        target, "w", compression=zipfile.ZIP_DEFLATED, compresslevel=1
    ) as z:
        z.write(candidate, "invsqrt.kmb")
        for file in ref:
            z.write(file, file.relative_to(base).as_posix())
    with zipfile.ZipFile(target) as z:
        if z.testzip() or len(z.namelist()) != len(ref) + 1:
            raise OSError("ZIP verification failed")
        print(z.namelist())
    print("Submission bytes", target.stat().st_size)


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument(
        "data",
        type=Path,
        help="Official data root containing verifiers and sample_submission",
    )
    parser.add_argument("out", type=Path)
    args = parser.parse_args()
    package(args.data, args.out)
