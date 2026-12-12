"""Certify a slope/carry upper bound from the exhaustive joint endpoint rows."""
import argparse
from fractions import Fraction
import math
import numpy as np


def cube_rows(h,path):
    n = 1 << h
    slopes = np.arange(1,n//2,2,dtype=np.int64)
    target = (slopes[:,None]*np.array([pow(3,g,n//2) for g in range(h+1)]))%(n//2)//2
    rows = np.memmap(path, dtype=np.uint32, mode='r')
    rows = rows.reshape(4,len(slopes),2*n,4,h+1)

    def apply(weights):
        # Each output is the largest weighted endpoint count at a fixed (k,a).
        score = np.einsum('kablg,lag->kab',rows,weights[:,target],optimize=False)
        return score.max(axis=2)

    return apply, target


def certify(h,path):
    n = 1 << h
    apply,target = cube_rows(h,path)
    weights = np.ones((4,n//4))
    for _ in range(32):
        update = apply(weights)
        update /= update.max()
        # Some slope components may have a different spectral radius.
        weights = np.maximum(update,0.005)
    vec = np.maximum(np.rint(weights*1000000).astype(np.int64),1)
    values = apply(vec)
    # The arithmetic certificate below is an exact rational comparison.
    factor = max(Fraction(int(v),int(w)*n**3) for v,w in zip(values.flat,vec.flat))
    report = -math.log2(float(factor))/h
    print('width',h,'factor',factor,'exponent',format(report,'.12f'),
          'weight_range',int(vec.min()),int(vec.max()))
    return factor


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('width',type=int)
    parser.add_argument('endpoint_file')
    args = parser.parse_args()
    certify(args.width,args.endpoint_file)
