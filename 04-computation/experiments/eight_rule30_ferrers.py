"""Exact finite checks for the center and its collision products."""

from itertools import product
from math import comb


def check(test):
    if not test:
        raise ArithmeticError("certificate failed")


def rank(xs):
    pivots = {}
    for z in xs:
        while z:
            i = z.bit_length()
            if i not in pivots:
                pivots[i] = z
                break
            z ^= pivots[i]
    return len(pivots)


def sample_products(c):
    outputs = set()
    for e in product([0,1],repeat=len(c)+1):
        if all(not e[i] or e[i+1] != bit for i,bit in enumerate(c)):
            outputs.add(sum((e[i] & e[i+1]) << i for i in range(0,len(c),2)))
    return outputs


def ferrers(c):
    runs = []
    for i,bit in enumerate(c):
        if bit:
            continue
        if i == 0 or c[i-1]:
            runs.append([])
        runs[-1].append(i)
    words = []
    for cuts in product(*[[None]+run for run in runs]):
        if any(b is not None and x[-1]+2 == b and a is not None
               for a,b,x in zip(cuts,cuts[1:],runs)):
            continue
        words.append(sum(1 << i for run,a in zip(runs,cuts)
                         if a is not None for i in run if i>=a))
    return words


def check_models():
    count = 0
    for w in range(1,9):
        for c in product([0,1],repeat=w):
            visible = {sum((r[i]&r[i+1])<<i for i in range(w))
                       for r in product([0,1],repeat=w+1)
                       if all(not r[i] or r[i+1] != bit for i,bit in enumerate(c))}
            check(set(ferrers(c)) == visible)
            z = sample_products(c)
            h = (w+1)//2
            for degree in range(h+1):
                subsets = [s for s in range(1<<h) if s.bit_count() <= degree]
                cols = [sum(int(all(not (s>>i & 1) or v>>(2*i)&1 for i in range(h)))<<j
                            for j,v in enumerate(z)) for s in subsets]
                limit = sum(comb(h+1-j,j) for j in range(degree+1))
                check(rank(cols)<=limit)
                if tuple(i%2 for i in range(w)) == c:
                    check(rank(cols)==limit)
            count += 1
    print("center words", count)
    for h in range(1,11):
        mask=(1<<(h-1))-1
        words = range(1<<h)
        clique = [w for w in words if w&1 and ((w|w>>1)&mask)==mask]
        colors = {((w>>1)|~w)&mask for w in words}
        check(len(clique)==len(colors))
        check(all(x==y or x&y&((x^y)>>1) for x in clique for y in clique))
        check(all((((w>>1)|~w)&mask) & w == (w>>1)&w for w in words))


def main():
    check_models()
    n = 1<<17
    x = 1
    c, m = [], []
    for t in range(n+1):
        c.append((x>>t)&1)
        m.append((x>>(t+1))&1)
        x = (x<<2)^((x<<1)|x)
    visible = [m[i]&m[i+1] for i in range(n)]
    check(all(v==(1-c[i])*m[i] for i,v in enumerate(visible)))
    for h in (5,6,7,8,10,12,16):
        rows = {}
        for base in range(2*h,n-2*h+1,2*h):
            v = sum(visible[base+2*i]<<i for i in range(h))
            row = sum(c[base+i]<<i for i in range(2*h))
            rows[v] = row
            for i in range(1,h):
                if v>>(i-1)&1:
                    check((v>>i&1) == int((row>>(2*i-1)&3) == 0))
        all_ones = (1<<h)-1
        holes = [i for i in range(1,h) if (all_ones ^ (1<<i)) in rows]
        clique = [x for x in rows if x&1 and (x | (x>>1))==all_ones]
        check(rank(rows[all_ones^(1<<i)] for i in holes) == len(holes))
        check(len({rows[x] for x in clique}) == len(clique))
        print(h, len(rows), len(clique), len(holes), rank(rows.values()))


    # Only product readings enter the greedy search, using disjoint tick pairs.
    for w in (32, 64, 128, 256, 512, 1024, 2048):
        starts = list(range(w, n-w+1, w))
        for kind in ("free", "Fibonacci", "dyadic"):
            if kind == "free":
                choices = list(range(w//2))
            elif kind == "Fibonacci":
                choices = [1, 2]
                while sum(choices[-2:]) < w//2:
                    choices.append(sum(choices[-2:]))
            else:
                choices = [1 << i for i in range(w.bit_length()-2)]
            left = starts
            ix, bases = [], []
            while left:
                candidates = []
                for i in choices:
                    if i in ix:
                        continue
                    a = [b for b in left if visible[b+2*i] and visible[b+2*i+1]]
                    v = [b for b in left if visible[b+2*i] and not visible[b+2*i+1]]
                    if v:
                        candidates.append((len(a), -i, a, v[0]))
                if not candidates:
                    break
                _, neg_i, left, b = max(candidates)
                ix.append(-neg_i)
                bases.append(b)
            for j, b in enumerate(bases):
                check(all(c[b+2*i+1] == int(j == k) for k, i in enumerate(ix[:j+1])))
            print("ticks", w, kind, len(ix), ix, bases)


if __name__ == "__main__":
    main()
