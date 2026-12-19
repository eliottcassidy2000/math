"""Actual tripling permutation on the marked rotational classes, no factor inputs."""
from collections import Counter
from math import gcd
from fermat_trace_pair import check, direct_rank


def inspect(n):
    k = 1 << n
    P = (1 << k)+1
    H = {pow(2,j,P) for j in range(2*k)}
    J = 1+(1 << (k//2))
    N = (P-1)//len(H)

    def w(x):
        return ((x-1) ^ (3*x%P-1)).bit_count()

    def rep(x):
        return min(x*h%P for h in H)

    sparse = {rep(1+(1 << d)) for d in range(2,k-1)}
    twins = {rep(J*x) for x in sparse}
    check(len(sparse) == len(twins) == k-3 and not (sparse & twins))
    check(Counter(w(x) for x in twins) == Counter({1:1, 3:2, 4:k-6}))
    palette = sparse | twins
    labels = {x*h%P:x for x in palette for h in H}
    check(len(labels) == len(palette)*len(H))
    check(all(gcd(x,P)==1 for x in palette))
    if n < 5:
        check({rep(x) for x in range(1,P) if w(x)==2} == sparse)

    lengths = []
    pending = palette.copy()
    while pending:
        start = min(pending)
        x, hits, size, raw, paired = start,0,0,0,0
        while True:
            mark = labels.get(x)
            if mark is not None:
                pending.remove(mark)
                hits += 1
                if n < 5:
                    raw |= int(mark in sparse) << size
                    paired |= 1 << size
            x = (3*x)%P
            size += 1
            if labels.get(x) == start:
                break
        lengths.append((size,hits))
        if n < 5:
            check(size == N and direct_rank(raw,N) == N)
            check(direct_rank(paired,N) == N//2)
    print('index, marked cycles (length, hits)',n, sorted(lengths))
    check(sum(t for d,t in lengths) == 2*(k-3))
    check(any(t % 2 for d,t in lengths) == (n == 5))


if __name__ == '__main__':
    for n in (3,4,5):
        inspect(n)
