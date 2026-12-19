"""Autocorrelation of the repeat set in the additive exponent coordinate."""
from collections import Counter
from fermat_trace_pair import Field, check


def test(n):
    k = 1 << n
    m = k // 2
    Q = 1 << m
    P = Q*Q+1
    f = Field(k)
    h = f.inv(next(x for x in range(1,P-1) if f.trace(x,k)))
    y = [0,h]
    for _ in range(P-1):
        y.append(f.mul(h,y[-1]) ^ y[-2])
    check(y[P] == 0 and all(y[1:P]))
    c = [t ^ f.sigma(t,m) for t in y[:P]]
    B = {i for i,d in enumerate(c) if d == 1}
    A = {(1+Q)*i%P for i in B}
    check(not A & B and len(A) == len(B))
    hits = Counter((j-i) % P for i in B for j in B)
    check(all(hits[i] <= 4 for i in range(1,P)))
    for i in B:
        check({j for j in B if (j+i)%P in B} == {i,-2*i%P,-i*((P+1)//2)%P})
    for i in A:
        check(hits[i] == 2+2*f.trace(f.inv(1^c[i]),m))
    union = set()
    for i in B:
        h0 = f.mul(y[i], y[i]^1)
        for gap in range(1,k):
            if gap == m:
                continue
            e = min(gap%m, m-gap%m)
            shift = 1 ^ (gap//m) ^ int(gap%m > m//2)
            h = shift
            for j in range(e):
                h ^= f.sigma(h0,j)
            N = f.mul(h0,f.sigma(h0,e))
            h2 = f.square(h)
            P0 = f.mul(f.square(h2),h2) ^ f.mul(h2,N^1) ^ 1
            count = sum(i*(1+sgn*(1<<gap)) % P in A for sgn in (-1,1))
            check(count == int(P0 == 0))
            if count:
                check(e != m//2 and 3*(1<<e) >= m)
                union.add(h0)
    check(len(union) <= 6*(1<<(m//2))-12)
    print('seed union for nonstandard gaps', len(union))
    print('n, size, histogram at nonidentity, histogram on A',n,len(B),
          sorted(Counter(hits[i] for i in range(1,P)).items()),
          sorted(Counter(hits[i] for i in A).items()))


if __name__ == '__main__':
    for n in (3,4):
        test(n)
