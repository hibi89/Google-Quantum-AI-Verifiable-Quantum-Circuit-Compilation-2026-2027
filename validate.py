"""Independent exhaustive numeric check, before the full circuit verifier."""

import dataclasses
import json
from decimal import Decimal, localcontext

import numpy as np

from thin_phase import Layout, build, fit

MAX_X = 3 * (2**10 - 2) ** 2


def model(x, lay):
    k, d, w, sq, prod, result = dataclasses.astuple(lay)[:6]
    s = (21 - np.floor(np.log2(x)).astype(np.int64)) // 2
    m = x << (2 * s)
    data = np.asarray(fit(lay)[0], dtype=np.int64)[m >> (20 - k)]
    y, h = data % 2**w, data >> w
    for j in range(1, d + 1):
        y -= ((m >> (20 - k - j)) & 1) * (h >> j)
    assert np.all((y > 0) & (y < 2**w))
    square = np.zeros_like(x)
    for j in range(1, w + 1):
        bit = (y >> (w - j)) & 1
        if sq >= 2 * j:
            square += bit << (sq - 2 * j)
        for l in range(j + 1, min(w, sq + 1 - j) + 1):
            square += (bit & (y >> (w - l))) << (sq + 1 - j - l)
    assert np.all(square < 2**sq)

    def rows(a, b, n, shift):
        t = np.zeros_like(x)
        for i in range(n):
            p = i + shift
            t += ((a >> i) & 1) * ((b << p) if p >= 0 else (b >> -p))
        return t

    z = rows(m, square, 22, prod - sq - 20)
    f = lay.residual_shift
    correction = (1 << prod) + (1 << (prod - f)) - z
    assert np.all((correction > 0) & (correction < 2 ** (prod - f + 1)))
    p = (
        (y << (result - w + 1))
        - (y << (result - w - f))
        + rows(y, correction, w, result - w - prod)
    )
    assert np.all((p > 0) & (p < 2 ** (result + 1)))
    return p << s


def validate(lay, step=1):
    worst, point, num = -1, 0, 0
    for left in range(1, MAX_X + 1, step * 65536):
        x = np.arange(left, min(left + step * 65536, MAX_X + 1), step, dtype=np.int64)
        y = model(x, lay)
        error = (
            np.abs(
                np.ldexp(y.astype(np.float64), -11 - lay.result_bits) * np.sqrt(x) - 1
            )
            * 2**24
        )
        j = int(error.argmax())
        if error[j] > worst:
            worst, point, num = float(error[j]), int(x[j]), int(y[j])
    with localcontext() as ctx:
        ctx.prec = 55
        ratio = (
            abs(Decimal(num) * Decimal(point).sqrt() / 2 ** (11 + lay.result_bits) - 1)
            * 2**24
        )
        assert abs(float(ratio) - worst) < 1e-7
    c = build(lay)
    return {
        "params": dataclasses.astuple(lay)[:6],
        "qubits": c.num_qubits,
        "toffoli": c.operation_statistics().num_toffoli_like,
        "step": step,
        "worst_x": point,
        "error_over_tol": float(ratio),
    }


if __name__ == "__main__":
    import sys

    lay = Layout(*map(int, sys.argv[1:]))
    print(json.dumps(validate(lay)))
