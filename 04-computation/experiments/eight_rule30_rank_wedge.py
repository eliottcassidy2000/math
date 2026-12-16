"""Python 3 / NumPy. Pass the 8388608 center bytes from eight_rule30.cpp."""
from collections import Counter
from fractions import Fraction
from hashlib import sha256
from pathlib import Path
import sys
import numpy as np


def check(ok):
    if not ok:
        raise ArithmeticError('certificate failed')


def mul(x,y):
    # F_8, modulus X^3+X+1
    z = 0
    while y:
        z ^= x if y & 1 else 0
        y >>= 1
        x <<= 1
        if x & 8:
            x ^= 11
    return z


def lines():
    for y in range(8):
        yield [8*x+y for x in range(8)]
    for slope in range(8):
        for v in range(8):
            yield [8*(v^mul(slope,x))+x for x in range(8)]


def initial(t,x):
    # At age t, bit i holds site i-t. Transform western bits to subset sums.
    a = np.unpackbits(np.frombuffer(x.to_bytes((2*t+8)//8, 'little'),np.uint8),
                      bitorder='little')
    y = np.zeros(2*t,np.uint8)
    y[:t+1] = a[t::-1]
    s = 1
    while s < 2*t:
        z = y.reshape(-1,2*s)
        z[:,s:] ^= z[:,:s]
        s *= 2
    check(np.all(y[:t] ^ y[t:]))
    return y


def controls():
    # Directly XOR all selected innovations on the physical triangle.
    rows = [{0}]
    for t in range(72):
        u = rows[-1]
        rows.append({j for j in range(-t-1,t+2)
                     if (j-1 in u)!=(j in u or j+1 in u)})
    for t in (1,2,4,8,16,32):
        x = sum(1 << (t+j) for j in rows[t])
        b = initial(t,x)
        for k in range(41):
            m = 0
            for i in range(k):
                u = rows[t+i]
                j = k-1-i
                while True:
                    m ^= (-j not in u and 1-j in u)
                    if not j:
                        break
                    j = (j-1)&(k-1-i)
            check(int(b[k%(2*t)])^m == int(0 in rows[t+k]))


def main(path):
    c = Path(path).read_bytes()
    check(sha256(c).hexdigest() ==
          '7bbb8f2bb6c33663514540767318cd01661960649ca74cf646b34aa0407ef435')
    N,S,Q,R = 2**22,64,2**16,8
    A = np.frombuffer(c, np.uint8, offset=N).reshape(Q,S).T
    f = []
    x = 1
    for t in range(8193):
        if t>=S and not (t & (t-1)):
            u = initial(t,x)
            f.append(u[(np.arange(256*S).reshape(256,S).T - t) % (2*t)])
        x = (x<<2)^(x|(x<<1))
    check(len(f)==R)
    count = Counter()
    pairs = Counter()
    lo,hi = Q,0
    for l,line in enumerate(lines()):
        b = np.stack([f[d][s] for d,s in enumerate(line)])
        check(len(set((b.T @ (1 << np.arange(R))).tolist())) == 256)
        y = np.bitwise_xor(A[line], np.tile(b,(1,Q//256)))
        code = y.T @ (1 << np.arange(R))
        h = np.bincount(code,minlength=256)
        lo = min(lo,int(h.min()))
        hi = max(hi,int(h.max()))
        for i in range(R):
            for j in range(i):
                pairs[tuple(sorted((line[i],line[j])))] += 1
                sign = np.tile(b[i]^b[j], Q//256)
                bins = np.bincount(code + sign.astype(np.int64)*256,
                                   minlength=512).reshape(2,256)
                score = bins[0]-bins[1]
                for v,n in zip(score,h):
                    if n:
                        count[int(n)] += 2*int(v)**2
                    else:
                        check(v==0)
    check(len(pairs)==2016 and set(pairs.values())=={1})
    bound = Fraction(S*S)/(S+sum(Fraction(z,n*Q) for n,z in count.items()))
    check((lo,hi) == (194,321))
    qmin = next(q for q in range(1,Q,2)
                if q*(256//q) <= lo and hi <= q*((256+q-1)//q))
    check(qmin == 161 and int(bound*10**6) == 51420477)
    print("min, max fiber, first compatible odd part",lo,hi,qmin)
    print("certified lower bound x 1e6 rounded down",int(bound*10**6))
    G=(1-2*A.astype(np.int64)) @ (1-2*A.astype(np.int64)).T
    energy = int((G*G).sum())
    check(bound <= Fraction((S*Q)**2,energy))
    check(energy == 275152693280)
    print("actual Gram moment",energy)


if __name__=='__main__':
    controls()
    main(sys.argv[1])
