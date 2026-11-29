"""Moon's cycle floors, ordered joins, and the remaining E61 charts."""
from collections import Counter
from functools import cache
from pathlib import Path

TARGET = (1 << 60) * ((1 << 61) - 1)


def cases():
    for line in Path(__file__).with_name("cases.txt").read_text().splitlines():
        if not line or line.startswith("#"):
            continue
        a, b, route, port, n, sign, residue, modulus, *weights = map(int, line.split())
        yield (a, b, route, port), n, sign, residue, modulus, (weights[:6], weights[6:])


@cache
def onto(n, r):
    if n == 0 or r == 0:
        return int(n == r)
    return r * (onto(n-1,r) + onto(n-1,r-1))


def images(n, rows):
    return [tuple(sum(c*onto(d,r) for r,c in enumerate(row,1)) for row in rows)
            for d in range(n+1)]


def partitions(total, least=1):
    if total == 0:
        yield ()
    for size in range(least,total+1):
        # Order two is impossible. The directed triangle has module ideal three.
        if size not in (2,3):
            for rest in partitions(total-size,size):
                yield (size,) + rest


@cache
def floor_polynomial(parts):
    if not parts:
        return (1,)
    size, *rest = parts
    smaller = floor_polynomial(tuple(rest))
    floor = [0]*(size+len(smaller))
    for j,c in enumerate(smaller):
        floor[j+size] += c
        for k in range(3,size+1,2):
            d = size-k+1
            floor[j+d] += 2*d*c
    return tuple(floor)


def scc_filter(n, sign, values, residue):
    targets = TARGET-sign, TARGET+sign
    stats = Counter()
    allowed = [(n,)] if residue else partitions(n)
    for parts in allowed:
        floors = floor_polynomial(parts)
        x,y = (v-sum(c*p[k] for c,p in zip(floors,values)) for k,v in enumerate(targets))
        if x < 0 or y < 0:
            stats["height"] += 1
            continue
        if (x,y) == (0,0):
            stats["open"] += 1
            continue
        first = sum(1 if k%2 else 2 for k in parts)
        determinants = [p[0]*y-p[1]*x for p in values[first:n:2]]
        if not determinants or min(determinants)>0 or max(determinants)<0:
            stats["slope"] += 1
            continue
        stats["open"] += 1
    return stats


def main():
    discarded = 0
    for key,n,sign,residue,_,rows in cases():
        values = images(n,rows)
        triangle_cap = min((y-v)//(2*d) for y,v,d in
                           zip((TARGET-sign,TARGET+sign),values[n],values[n-2]))
        stats = scc_filter(n,sign,values,residue)
        if not stats["open"]:
            discarded += 1
            print("excluded",key,n,sign,"triangle cap",triangle_cap,"partitions",dict(stats))
    print("excluded cases",discarded)
    assert discarded==3


if __name__ == "__main__":
    main()
