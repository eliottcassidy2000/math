"""Reciprocal traces, one-variable derivatives and repeat gaps, standard library."""
from fermat_trace_pair import Field, check


def mul(a, b):
    c = 0
    while b:
        j = (b & -b).bit_length()-1
        c ^= a << j
        b &= b-1
    return c


def square(a):
    return mul(a, a)


def derivative(a):
    return (a >> 1) & ((1 << (2*a.bit_length()))//3)


def rem(a, b):
    while a.bit_length() >= b.bit_length():
        a ^= b << (a.bit_length()-b.bit_length())
    return a


def gcd(a, b):
    while b:
        a,b = b,rem(a,b)
    return a


def irreducible(f, d):
    # The only prime divisor of d > 1 here is 3.
    check(f.bit_length() == d+1)
    if d == 1:
        return
    x = 2
    for j in range(1,d+1):
        x = rem(square(x), f)
        if 3*j == d:
            check(gcd(x ^ 2, f) == 1)
    check(x == 2)


def compose(f, g):
    a = 0
    for i in reversed(range(f.bit_length())):
        a = mul(a,g) ^ (f >> i & 1)
    return a


def test_polynomials(depth):
    s,v = 1,2
    t,w = 2,1
    R = 2  # R(T) = T at date zero
    for j in range(depth+1):
        d = 3**j
        check(s.bit_length()-1 == (d-1)//2)
        check(v.bit_length()-1 == d)
        check(w.bit_length()-1 == d-1)
        z = derivative(s)
        check(v == ((square(s) ^ mul(s,z) ^ (square(z)<<1))<<1))
        check(R == ((compose(s,6)<<1) ^ mul(6,compose(z,6))))
        check(compose(s,6) == (R ^ compose(R,3)))
        irreducible(square(s) ^ v ^ 1,d)
        s,v = mul(s,square(s)^v^1), mul(v,square(v^s^1))
        t,w = mul(t,square(t)^w^1), mul(w,square(w^t^1))
        R = mul(R,square(R)^1)
    print('last polynomial date, degree of last tested quotient', depth,d)


def test_seeds(m):
    field = Field(m)
    M,I,Q = field.mul,field.inv,field.square
    tr = lambda a: field.trace(a,m)
    C = [a for a in range(1,1<<m) if tr(a) and tr(I(a))]
    s,K = 1,1
    while s < m:
        s,K = 2*s, (2<<s)-K*K
    check(4*len(C) == (1<<m)+1+K)
    visits = [0]*7

    def left(u,w):
        h = M(u,I(1 ^ u ^ M(Q(u),w)))
        return u ^ h ^ Q(h)

    for a in C:
        for u,w,S,V in [(a,Q(I(a)),a,1),(I(a),a,1,a)]:
            for j in range(7):
                A,B = left(u,w),left(w,Q(u))
                check((A == u) == (V == 1))
                check((B == w) == (S == 1))
                check(M(u,V) == S and M(V,M(Q(u),w)) == 1)
                if j and (A == u or B == w):
                    check(3**j > m)
                    visits[j] += 1
                u,w = A,B
                S,V = M(S,Q(S)^V^1),M(V,Q(V^S^1))
    check(all(total <= 4*(3**j-1) for j,total in enumerate(visits)))
    print('m, seeds per coordinate, repeat hits at dates 1..6',m,len(C),visits[1:])


if __name__ == '__main__':
    test_polynomials(6)
    for m in (4,8,16):
        test_seeds(m)
    H = 2709822654
    check(3**20 < 2**32)
    check(3**79335 < 2**125743 and 125743*(H+1) <= 79335*(2**32-4))
