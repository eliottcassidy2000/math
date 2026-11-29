"""Exact cycle selection and color evaluations for a gate with one successor."""
from functools import cache
from math import comb, gcd
from pathlib import Path

HERE = Path(__file__).resolve().parent
CLASSES = HERE.parents[2] / "session212/cycle-levels"
E = 2**60 * (2**61 - 1)


def cases():
    return [list(map(int, line.split())) for line in (HERE/"cases.txt").read_text().splitlines()[1:]]


def backbone(b):
    return tuple(sum(1 << j for j in range(b) if j == i-1 or j > i+1) for i in range(b))


def start_weights(b):
    h = [1, 1, 1]
    while len(h) < b:
        h.append(sum(h[-3:]))
    return (1,) if b == 1 else (sum(h[:b-2]), *reversed(h[:b-1]))


def select(weights, cycles):
    # Dictionary order gives a fixed selector when multiple masks have the same sum.
    subsets = {0: 0}
    for i, value in enumerate(weights):
        for total, mask in list(subsets.items()):
            subsets.setdefault(total+value, mask | (1<<i))
    return subsets[cycles]


def kernel(rows, mask, max_q=6):
    b = len(rows)
    full = (1<<b)-1

    @cache
    def paths(s, i, j):
        if not (s >> i & 1 and s >> j & 1):
            return 0
        if i == j:
            return int(s == 1<<i)
        return sum(paths(s^(1<<i),k,j) for k in range(b) if s & rows[i] & (1<<k))

    @cache
    def height(s):
        return sum(paths(s,i,j) for i in range(b) for j in range(b)) if s else 1

    @cache
    def colors(s,q):
        if q == 0:
            return int(s == 0)
        t = s
        value = colors(s,q-1)
        while t:
            value += height(t)*colors(s^t,q-1)
            t = (t-1) & s
        return value

    selected = [i for i in range(b) if mask>>i & 1]
    fn = []
    for q in range(1,max_q+1):
        A = C = 0
        D = q*colors(full,q)
        for s in range(1,full+1):
            rest = full ^ s
            a = sum(paths(s,i,j) for i in selected for j in range(b))
            term = q * colors(rest,q) * a
            A += term
            C += -term if s.bit_count() % 2 else term
            if s.bit_count()%2 == 0:
                cross = sum(paths(s,i,j) for i in selected for j in range(b) if j not in selected)
                D += 2*q*colors(rest,q)*cross
        fn.append((C,D-A-C,A))
    z = sum(paths(full,i,j) for i in selected for j in range(b))
    return z, fn


def image(coeffs, values):
    return sum(a*sum((-1)**(r-j)*comb(r,j)*values[j] for j in range(r+1))
               for r,a in enumerate(coeffs,1))


def witness(case, rows, mask, factors):
    m = case[4]-len(rows)-1
    blocks = [tuple(map(int,line.split())) for line in (HERE/'blocks.txt').read_text().splitlines()]
    singles = m-sum(blocks[k][0] for k in factors)
    assert singles >= 0
    w = []
    for q in range(8):
        value=q**singles
        for k in factors:
            value *= blocks[k][q] if q else 0
        w.append(value)
    z, op=kernel(rows,mask)
    vr=[0]+[sum(coeff*w[q+d-1] for d,coeff in enumerate(row))
            for q,row in enumerate(op,1)]
    heights = image(case[8:14],vr),image(case[14:20],vr)
    return z*w[1], gcd(*vr), heights


def main():
    rows=backbone(9)
    weights=start_weights(9)
    assert weights==(37,31,17,9,5,3,1,1,1)
    charts=cases()
    for r,d in sorted({(c[6],c[7]) for c in charts if c[6]}):
        mask=select(weights,r)
        z,_,_=witness(next(c for c in charts if c[6:8]==[r,d]),rows,mask,[])
        assert z==r
        print('required',r,'mod',d,'chosen exact cycles',z,'mask',mask)
    for idx,b,id_,mask,factors in [(46,8,5121,34,[]),(18,8,6225,27,[0])]:
        qrows=tuple(map(int,(CLASSES/f'classes{b}.rows').read_text().splitlines()[id_].split()))
        c=charts[idx]
        z,g,heights=witness(c,qrows,mask,factors)
        targets=(E-c[5],E+c[5])
        print('case',c[:8],'backbone',qrows,'mask',mask,'factors',factors,'cycles',z,
              'six-slot gcd',g,'heights',heights,'errors',tuple(h-t for h,t in zip(heights,targets)))
        assert z % c[7] == c[6]


if __name__=='__main__':
    main()
