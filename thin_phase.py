"""THIN PHASE — inverse-square-root phase compiler for the Google Quantum AI benchmark.

Requires Google's unmodified competition verifiers/invsqrt/nr_reference_circuit.py
and the corresponding kickmix package. We reuse Google's elementary arithmetic
helpers. The quantized interval fit, low-width interpolation, parity-based
denormalization and circuit schedule below are specific to this entry.
"""
from dataclasses import dataclass
from functools import lru_cache
import numpy as np
import kickmix as km
import nr_reference_circuit as nr


@dataclass(frozen=True)
class Layout:
    segment_bits: int = 5
    fine_bits: int = 8
    seed_bits: int = 15
    square_bits: int = 28
    product_bits: int = 28
    result_bits: int = 29


@lru_cache(None)
def fit(lay):
    """Fit integer slopes and offsets to the exact shift-and-add implementation."""
    k, d, w = lay.segment_bits, lay.fine_bits, lay.seed_bits
    assert 0 < d <= min(w-k-1, 20-k)
    unit = 1 << w
    prefix = np.arange(1<<k, 4<<k)[:,None]
    t = np.arange(1<<d)[None,:]
    lo = ((prefix << d) + t) / 2**(k+d)
    hi = lo + 2.**(-k-d) - 2.**-20
    ymin, ymax = unit/np.sqrt(hi), unit/np.sqrt(lo)
    a = prefix / 2**k
    sec = np.rint(unit*(1/np.sqrt(a)-1/np.sqrt(a+2.**-k))).astype(np.int64)
    q = w-k-1
    best = np.full(len(prefix),np.inf)
    offsets = np.zeros(len(prefix),np.int64)
    slopes = offsets.copy()
    for delta in range(-12,13):
        h = np.clip(sec+delta,1,(1<<q)-1)
        diff = sum(((t>>(d-j))&1) * (h>>j) for j in range(1,d+1))
        center = ((ymin+diff).min(1)+(ymax+diff).max(1))/2
        b = np.clip(np.rint(center).astype(np.int64),1,unit-1)
        quant = b[:,None]-diff
        err = np.maximum(abs(quant/ymax-1),abs(quant/ymin-1)).max(1)
        good = err < best
        offsets[good],slopes[good],best[good] = b[good],h[good,0],err[good]
    words = [0]*(1<<k) + [int(b)+(int(h)<<w) for b,h in zip(offsets,slopes)]
    return words, float(best.max())


def seed(builder, inverse, lay, x, y, slope):
    w,k,d=lay.seed_bits,lay.segment_bits,lay.fine_bits
    target=km.array([*y,*slope])
    args=dict(table=fit(lay)[0],address=x[-2-k:],target=target)
    if not inverse:
        builder.init_lookup(**args)
    tmp=builder.alloc_qubits(w)
    for j in range(1,d+1):
        terms=[(slope[i],i-j) for i in range(j,len(slope))]
        if terms:
            nr._add_row(builder,inverse,x[20-k-j],terms,y,tmp,subtract=True)
    builder.free(tmp)
    if inverse:
        builder.del_lookup(**args)


def denormalize(builder, inverse, flags, out):
    # A unary prefix of length s has parity floor(s / 2**b) mod 2
    # when sampling every 2**b-th element, starting at 2**b - 1.
    for bit in range(len(flags).bit_length()):
        stride=1<<bit
        sampled=flags[stride-1::stride]
        for x in sampled[1:]:
            builder.cx(x,sampled[0])
        (builder.right_rotate if inverse else builder.left_rotate)(out,stride,control=sampled[0])
        for x in reversed(list(sampled[1:])):
            builder.cx(x,sampled[0])


def build(lay=Layout()):
    b=km.CircuitBuilder()
    x=b.create_quantum_register(22,name='x')
    flags=b.alloc_qubits(10)
    nr._normalize(b,False,x,flags)
    y=b.alloc_qubits(lay.seed_bits)
    slope=b.alloc_qubits(lay.seed_bits-lay.segment_bits-1)
    seed(b,False,lay,x,y,slope)
    sq=b.alloc_qubits(lay.square_bits)
    def stage(fn,inv,a,dest):
        tmp=b.alloc_qubits(len(dest))
        fn(b,inv,*a,dest,tmp)
        b.free(tmp)
    stage(nr._square,False,[y],sq)
    z=b.alloc_qubits(lay.product_bits+2)
    stage(nr._multiply_m,False,[x,sq],z)
    nr._correct(b,False,z)
    p=b.alloc_qubits(lay.result_bits+1)
    stage(nr._multiply_y0,False,[y,z],p)
    tail=b.alloc_qubits(10)
    out=km.array([*p,*tail])
    denormalize(b,False,flags,out)
    nr._phase_by_bits(b,out)
    denormalize(b,True,flags,out)
    b.free(tail)
    stage(nr._multiply_y0,True,[y,z],p)
    b.free(p)
    nr._correct(b,True,z)
    stage(nr._multiply_m,True,[x,sq],z)
    b.free(z)
    stage(nr._square,True,[y],sq)
    b.free(sq)
    seed(b,True,lay,x,y,slope)
    b.free(y)
    b.free(slope)
    nr._normalize(b,True,x,flags)
    b.free(flags)
    return b.finish_circuit()


if __name__=='__main__':
    import sys
    c=build()
    print('Max relative seed error', fit(Layout())[1])
    print(c.num_qubits, c.operation_statistics().num_toffoli_like)
    c.to_file(sys.argv[1],format='kmb')
