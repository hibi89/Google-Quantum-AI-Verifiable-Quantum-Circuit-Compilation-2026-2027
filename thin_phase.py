"""THIN PHASE — inverse-square-root phase compiler for the Google Quantum AI benchmark.

Requires Google's unmodified competition verifiers/invsqrt/nr_reference_circuit.py
and the corresponding kickmix package. We reuse Google's elementary arithmetic
helpers. The quantized interval fit, low-width interpolation, parity-based
denormalization and circuit schedule below are specific to this entry.
"""

from dataclasses import dataclass
from functools import lru_cache

import kickmix as km
import nr_reference_circuit as nr
import numpy as np


@dataclass(frozen=True)
class Layout:
    segment_bits: int = 5
    fine_bits: int = 7
    seed_bits: int = 15
    square_bits: int = 27
    product_bits: int = 28
    result_bits: int = 28
    residual_shift = 11


@lru_cache(None)
def fit(lay):
    """Fit integer slopes and offsets to the exact shift-and-add implementation."""
    k, d, w = lay.segment_bits, lay.fine_bits, lay.seed_bits
    assert 0 < d <= min(w - k - 1, 20 - k)
    unit = 1 << w
    prefix = np.arange(1 << k, 4 << k)[:, None]
    t = np.arange(1 << d)[None, :]
    lo = ((prefix << d) + t) / 2 ** (k + d)
    hi = lo + 2.0 ** (-k - d) - 2.0**-20
    ymin, ymax = unit / np.sqrt(hi), unit / np.sqrt(lo)
    a = prefix / 2**k
    sec = np.rint(unit * (1 / np.sqrt(a) - 1 / np.sqrt(a + 2.0**-k))).astype(np.int64)
    q = w - k - 1
    best = np.full(len(prefix), np.inf)
    offsets = np.zeros(len(prefix), np.int64)
    slopes = offsets.copy()
    for delta in range(-12, 13):
        h = np.clip(sec + delta, 1, (1 << q) - 1)
        diff = sum(((t >> (d - j)) & 1) * (h >> j) for j in range(1, d + 1))
        center = ((ymin + diff).min(1) + (ymax + diff).max(1)) / 2
        b = np.clip(np.rint(center).astype(np.int64), 1, unit - 1)
        quant = b[:, None] - diff
        err = np.maximum(abs(quant / ymax - 1), abs(quant / ymin - 1)).max(1)
        good = err < best
        offsets[good], slopes[good], best[good] = b[good], h[good, 0], err[good]
    words = [0] * (1 << k) + [int(b) + (int(h) << w) for b, h in zip(offsets, slopes)]
    return words, float(best.max())


def seed(builder, inverse, lay, x, y, slope):
    w, k, d = lay.seed_bits, lay.segment_bits, lay.fine_bits
    target = km.array([*y, *slope])
    args = {"table": fit(lay)[0], "address": x[-2 - k :], "target": target}
    if not inverse:
        builder.init_lookup(**args)
    tmp = builder.alloc_qubits(w)
    for j in range(1, d + 1):
        terms = [(slope[i], i - j) for i in range(j, len(slope))]
        if terms:
            nr._add_row(builder, inverse, x[20 - k - j], terms, y, tmp, subtract=True)
    builder.free(tmp)
    if inverse:
        builder.del_lookup(**args)


def denormalize(builder, inverse, flags, out):
    # A unary prefix of length s has parity floor(s / 2**b) mod 2
    # when sampling every 2**b-th element, starting at 2**b - 1.
    for bit in range(len(flags).bit_length()):
        stride = 1 << bit
        sampled = flags[stride - 1 :: stride]
        for x in sampled[1:]:
            builder.cx(x, sampled[0])
        (builder.right_rotate if inverse else builder.left_rotate)(
            out, stride, control=sampled[0]
        )
        for x in reversed(list(sampled[1:])):
            builder.cx(x, sampled[0])


def short_square(b, inv, y, sq, tmp):
    # Sum from small weights to large. At the start of row k, the preceding
    # tail is below 2^-k, and its truncated square is below 2^-2k.
    w, ws = len(y), len(sq)
    for k in range(1, w + 1) if inv else range(w, 0, -1):
        diag = ws - 2 * k
        if diag >= 0 and not inv:
            b.cx(y[w - k], sq[diag])
        terms = [
            (y[w - j], ws + 1 - k - j)
            for j in range(k + 1, w + 1)
            if ws + 1 - k - j >= 0
        ]
        if terms:
            nr._add_row(b, inv, y[w - k], terms, sq[: diag + 2], tmp)
        if diag >= 0 and inv:
            b.cx(y[w - k], sq[diag])


def m_low(b, inv, x, sq, z):
    # Retain only the low bits of the product nearest 1.
    tmp = b.alloc_qubits(len(z))
    for i in reversed(range(len(x))) if inv else range(len(x)):
        bit = x[i]
        delta = len(z) + 10 - len(sq) + i - 20
        terms = [(sq[j], j + delta) for j in range(len(sq)) if 0 <= j + delta < len(z)]
        if terms:
            nr._add_row(b, inv, bit, terms, z[: min(len(z), len(z) + 10 + i - 19)], tmp)
    b.free(tmp)


def residual(b, inv, z):
    offset = (1 << (len(z) - 1)) + 1
    if inv:
        b.isub(offset, target=z)
        b.x(z)
    else:
        b.x(z)
        b.iadd(offset, target=z)


def seed_product(b, inv, lay, y, z, p):
    # f = 1 + 2^-11 - z approximates the small correction, bounded < 2^-10.
    # p = (2 - 2^-11) y + T(y f). Accumulate T(y f) in the low bits first.
    w, wp, wz = lay.seed_bits, lay.result_bits, lay.product_bits
    shift = lay.residual_shift
    low = p[: wp - shift + 1]

    def base():
        (b.isub if inv else b.iadd)(y, target=p[wp - w + 1 :])

    def tweak():
        (b.iadd if inv else b.isub)(y, target=p[wp - w - shift :])

    if inv:
        tweak()
        base()
    # Borrow the still-clean high bits of p while accumulating the low rows.
    extra = b.alloc_qubits(len(low) - shift)
    tmp = km.array([*p[len(low) :], *extra])
    for i in reversed(range(len(y))) if inv else range(len(y)):
        bit = y[i]
        delta = wp - wz + i - w
        terms = [(z[j], j + delta) for j in range(len(z)) if 0 <= j + delta < len(low)]
        if terms:
            nr._add_row(b, inv, bit, terms, low[: len(low) + i + 1 - w], tmp)
    b.free(extra)
    if not inv:
        base()
        tweak()


def build(lay=Layout()):
    b = km.CircuitBuilder()
    x = b.create_quantum_register(22, name="x")
    flags = b.alloc_qubits(10)
    nr._normalize(b, False, x, flags)
    y = b.alloc_qubits(lay.seed_bits)
    slope = b.alloc_qubits(lay.seed_bits - lay.segment_bits - 1)
    seed(b, False, lay, x, y, slope)
    sq = b.alloc_qubits(lay.square_bits)

    def square(inv):
        tmp = b.alloc_qubits(len(sq))
        short_square(b, inv, y, sq, tmp)
        b.free(tmp)

    square(False)
    z = b.alloc_qubits(lay.product_bits - lay.residual_shift + 1)
    m_low(b, False, x, sq, z)
    residual(b, False, z)
    p = b.alloc_qubits(lay.result_bits + 1)
    seed_product(b, False, lay, y, z, p)
    tail = b.alloc_qubits(10)
    out = km.array([*p, *tail])
    denormalize(b, False, flags, out)
    nr._phase_by_bits(b, out)
    denormalize(b, True, flags, out)
    b.free(tail)
    seed_product(b, True, lay, y, z, p)
    b.free(p)
    residual(b, True, z)
    m_low(b, True, x, sq, z)
    b.free(z)
    square(True)
    b.free(sq)
    seed(b, True, lay, x, y, slope)
    b.free(y)
    b.free(slope)
    nr._normalize(b, True, x, flags)
    b.free(flags)
    return b.finish_circuit()


if __name__ == "__main__":
    import sys

    c = build()
    print("Max relative seed error", fit(Layout())[1])
    print(c.num_qubits, c.operation_statistics().num_toffoli_like)
    c.to_file(sys.argv[1], format="kmb")
