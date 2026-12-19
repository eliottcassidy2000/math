"""Exact rank of the two repeat markers and composite missed swaps."""
from fermat_trace_pair import Field, check, direct_rank


def clock(n):
    k = 1 << n
    m = k//2
    q = 1 << m
    p = q*q+1
    field = Field(m)
    tr, sq, mul = field.trace, field.square, field.mul
    seeds = {c for c in range(1,q) if tr(c,m) and tr(field.inv(c),m)}
    reps = sorted(c for c in seeds if all(field.sigma(c,i) >= c for i in range(m)))
    check(len(reps)*m == len(seeds) and len(reps)%2 == 1)
    L = (p-1)//(4*k)

    def ladder(c,e):
        # Elements A+B*T with T^2=T+c, Dickson indices d,d+1.
        def square(x):
            a,b = x
            return sq(a)^mul(c,sq(b)),sq(b)

        def cross(x,y):
            a,b = x
            d,f = y
            return mul(a,d)^mul(c,mul(b,f)), mul(a,f)^mul(b,d)^mul(b,f)^1

        x,y = (0,0),(0,1)
        for digit in bin(e)[2:]:
            z = cross(x,y)
            x,y = (square(x),z) if digit == '0' else (z,square(y))
        a,b = x
        return b, sq(a)^mul(a,b)^mul(c,sq(b))

    def success(s):
        e = pow(3,s,p)
        return sum(ladder(c,e)[1] == 1 for c in reps)

    print('n, classes, successful by dyadic lag up to L', n,len(reps),
          [success(1 << j) for j in range(L.bit_length())])
    if n <= 4:
        c = reps[0]
        S,V = 1,c
        A,B = 0,0
        for j in range(2*L):
            check((S,V) == ladder(c,pow(3,j,p)))
            A |= (V == 1) << j
            B |= (S == 1) << j
            S,V = mul(S,sq(S)^V^1), mul(V,sq(S^V^1))
        check(not (A & B) and A.bit_count() == len(reps))
        check((A >> L) | ((A & ((1 << L)-1)) << L) == B)
        check(direct_rank(A,2*L) == direct_rank(B,2*L) == 2*L)
        check(direct_rank((A ^ B) & ((1<<L)-1),L) == L)
        check(success(L) == len(reps))
        shifts = {(a-b)%(2*L) for a in range(2*L) if (A>>a)&1
                  for b in range(2*L) if (B>>b)&1}
        print('ranks, number of lags admitting any swap',2*L,L,len(shifts))
    else:
        check(success(L) < len(reps))


if __name__ == '__main__':
    for n in (3,4,5):
        clock(n)
