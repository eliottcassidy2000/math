"""Exact Collatz/Rule 90 sampling checks on the single-seed center.
Usage: python3 eight_rule30_mergers.py path/to/bits
"""
from collections import Counter, defaultdict
from fractions import Fraction
from hashlib import sha256
from itertools import combinations
from pathlib import Path
import sys


def check(ok):
    if not ok:
        raise ArithmeticError("failed rank check")


def iterate(x, k):
    parity = 0
    for i in range(k):
        parity |= (x & 1) << i
        x = (3*x+1)//2 if x & 1 else x//2
    return x, parity


def pascal(x, k):
    # Advance the whole parity word by adjacent XOR and read the edge.
    w = 0
    for i in range(k):
        w |= (x & 1) << i
        x ^= x >> 1
    return w


def multiply(x, y, k):
    z = 0
    while x:
        if x & 1:
            z ^= y
        x >>= 1
        y <<= 1
    return z & ((1 << k)-1)


def branches(u, depth=14):
    # Two odd steps, with a and b inverse ticks ending in each odd lift.
    out = []
    for a in range(1, depth):
        t = (u << a)-1
        if t % 9 not in (3, 6):
            continue
        for b in range(1, depth-a+1):
            x = ((t//3) << b)-1
            if x % 9 in (3, 6):
                out.append((x//3) << (depth-a-b))
    return sorted(out)


root = [64, 80, 85, 104, 106, 113, 136, 140]


def inversion():
    for d in (13, 14):
        counts = []
        for u in range(1, 27):
            if not u % 3:
                continue
            ns = branches(u,d)
            q = [iterate(x,d) for x in ns]
            check(all(x % 3 and y == u and w.bit_count() == 2
                      for x,(y,w) in zip(ns,q)))
            check(len({x % (1 << d) for x in ns}) == len(ns))
            counts.append(len(ns))
        print('two odd, length', d, 'multiplicities', counts)
        if d == 14:
            check(min(counts) == 8)
        else:
            check(min(counts) < 8)
    level = root
    for r in range(1, 5):
        k = 14*r-3
        check(len(set(level)) == 8**r)
        for x in level:
            check(x < 1 << k)
            y,w = iterate(x,k)
            check(y == 2 and w.bit_count() == 2*r+1 and x % 3)
            for high in (1,3,12):
                check(iterate((high << k)+x,k) == (2+3*9**r*high,w))
        # The hidden parity forms pulled back through the inverse Pascal map.
        for x in level:
            recovered=pascal(label(x,k),k)
            for j in range(r-1):
                check(((recovered>>(14*j))&16383).bit_count()==2)
            check((recovered>>(14*(r-1))).bit_count()==3)
        for j in range(1, r+1):
            v = min(14*j,k)
            check(max(Counter(x % (1<<v) for x in level).values()) <= 8**(r-j))
        if r < 4:
            level = [x for u in level for x in branches(u)[:8]]


def label(x,k):
    return pascal(iterate(x,k)[1],k)


def valuation(x):
    return (x & -x).bit_length()-1


def masks(k, multipliers):
    s = [label(x,k) for x in root]
    d = Counter()
    for a in multipliers:
        check(a & 1)
        for i,j in combinations(s,2):
            d[multiply(i^j,a,k)] += 2
        d[0] += len(s)
    return d


def geometry():
    for k in range(3,12):
        labels = [label(i,k) for i in range(1<<k)]
        check(len(set(labels)) == 1<<k)
        for x,y in enumerate(labels):
            check(pascal(y,k) == iterate(x,k)[1])
            for j in range(k):
                check(valuation(y^labels[x^(1<<j)]) == j)
    # Direct mask histogram vs the independently predicted lag strata.
    for k in range(11,13):
        m = masks(k,range(1,1<<k,2))
        check(sum(m.values()) == 64 << (k-1))
        p = Counter(valuation(x^y) for x in root for y in root if x!=y)
        check(m[0] == 8 << (k-1))
        for a in range(1,1<<k):
            v = valuation(a)
            check(m[a] == (p[v] << v))
    # Without averaging shears, upper digits can be invisible.
    m = masks(11,[1])
    blind = next(x for x in range(1,2048) if all((x&a).bit_count()%2==0 for a in m))
    check(blind==255)
    print("sample nonconstant invisible character",blind)


def probe(data,k,ell):
    R,C = 1<<k,1<<ell
    rows = [int.from_bytes(data[x::R],'little') for x in range(R)]
    def square(i,j):
        return (C-2*(rows[i]^rows[j]).bit_count())**2
    p = [0]*R
    p[0] = R*C*C
    for i in range(R):
        for j in range(i):
            p[i^j] += 2*square(i,j)
    g = sum(p)
    purity = Fraction(g,(R*C)**2)

    def score(m):
        return Fraction(sum(n*p[a] for a,n in m.items()),sum(m.values())*R*C*C)
    fixed = score(masks(k,[1]))
    mixed = score(masks(k,range(1,R,2)))
    check(mixed >= purity and fixed >= purity)
    # Check direct Collatz classes before any change of address.
    groups = defaultdict(list)
    for x in range(R):
        t,w = iterate(x,k)
        groups[t,w.bit_count()].append(x)
    cost = sum(Fraction(sum(square(i,j) for i in a for j in a),len(a))
               for a in groups.values()) / (R*C*C)
    check(purity <= cost <= 1)
    if k==ell==11:
        check(g == 17172272960)
    print('k,ell', k,ell, 'Gram',g, 'D',float(1/purity))
    print("one packet",fixed,"all odd",mixed,"off-diagonal",(8*mixed-1)/7)
    print("classes",len(groups),"unshifted rank >=",float(1/cost))
    return purity,fixed,mixed



def actual_tiles(data):
    # All 2^22 translated 8x8 tiles for the first packet, identity multiplier.
    # Store each eight-bit row in one byte. Gram/8 and diamond counts are
    # checked independently against the direct mask sum below.
    import numpy as np
    k=11
    n=1<<k
    code=np.array([label(x,k) for x in root],dtype=np.int32)
    A=np.frombuffer(data,dtype=np.uint8,offset=n*n).reshape(n,n).T
    pop=np.array([x.bit_count() for x in range(256)],dtype=np.int16)
    score=(8-2*pop)**2
    rows=np.zeros(A.shape,dtype=np.uint8)
    shift=np.arange(n,dtype=np.int32)
    for j,s in enumerate(code):
        rows |= A[:,shift^s] << j
    hist=Counter()
    lifted=(8*8**4-2*8**2)//3-8**3
    for i in range(0,n,128):
        tile=rows[(shift[i:i+128,None]^code).T]
        g=np.full((128,n),512,dtype=np.int32)
        for h,l in combinations(range(8),2):
            g+=2*score[tile[h]^tile[l]]
        for val,cnt in enumerate(np.bincount(g.ravel())):
            if cnt:
                check(512<=val<=4096 and (4096-val)%8==0)
                hist[val]+=int(cnt)
    check(sum(hist.values())==n*n)
    # A second route packs whole rows of center bits as big integers.
    # For each pair of masks the number of negative rectangles is the
    # Hamming distance from the translated first difference.
    counts=masks(k,[1])
    total=0
    table=lambda v:[int.from_bytes(row.tobytes(),'little')
                    for row in np.packbits(v,axis=1,bitorder='little')]
    raw=table(A)
    for b,nb in counts.items():
        moved=table(A[:,shift^b])
        delta=[x^y for x,y in zip(raw,moved)]
        for a,na in counts.items():
            odd=sum((z^delta[i^a]).bit_count() for i,z in enumerate(delta))
            total+=na*nb*(n*n-2*odd)
    check(total==sum(v*c for v,c in hist.items()))
    check((min(hist),max(hist),len(hist),total)==(632,2400,91,4026627328))
    check(Fraction(total-960*n*n,n*n*3136)==Fraction(373,51380224))
    print("first level tiles: Gram range, distinct, modes",min(hist),max(hist),len(hist),hist.most_common(4))
    print("diamonds range",lifted-max(hist),lifted-min(hist))
    print("total, probability-weighted mean purity, nondegenerate rectangle mean",
          total,Fraction(total,n*n*4096),Fraction(total-960*n*n,n*n*3136))


def main():
    inversion()
    geometry()
    data = Path(sys.argv[1]).read_bytes()
    check(sha256(data).hexdigest() ==
          '7bbb8f2bb6c33663514540767318cd01661960649ca74cf646b34aa0407ef435')
    actual_tiles(data)
    for ell in (9,10,11):
        n=1<<(11+ell)
        probe(data[n:2*n],11,ell)
    bits=bytes(i.bit_count()%2 for i in range(1<<17))
    check(probe(bits,11,6)==(1,1,1))
    bits=bytes(((i>>11)&i).bit_count()%2 for i in range(1<<17))
    check(probe(bits,11,6)[0]==Fraction(1,64))


if __name__ == "__main__":
    main()
