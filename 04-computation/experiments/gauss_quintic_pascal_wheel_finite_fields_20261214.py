"""Exact replay for the quintic Pascal wheel and signed trace reconstruction."""
from math import isqrt

def finite_field_test(p, degree):
    q = p**degree
    if degree == 1:
        def add(u, v): return (u+v) % p
        def mul(u, v): return u*v % p
    elif degree == 2:
        squares = {x*x % p for x in range(p)}
        nonsquare = next(x for x in range(1,p) if x not in squares)
        def add(u, v):
            a,b = u%p, u//p
            c,d = v%p, v//p
            return (a+c)%p + p*((b+d)%p)
        def mul(u, v):
            a,b = u%p, u//p
            c,d = v%p, v//p
            return (a*c+nonsquare*b*d)%p + p*((a*d+b*c)%p)
    else:
        raise ValueError(degree)
    values = set()
    squares = {mul(x,x) for x in range(q)}
    trace = -1
    branches = 0
    torsion = 0
    for x in range(q):
        x2 = mul(x,x)
        x3 = mul(x2,x)
        values.add(mul(mul(x2,x2),add(x,1)))
        crit = add(add(x3,mul(5%p,x)),(-10)%p)
        branches += crit == 0
        div2 = add(add(add(x3,mul(25%p,x2)),mul(200%p,x)),400%p)
        torsion += div2 == 0
        if x != 2:
            discriminant = mul(add(add(mul(p-1,x3),mul(p-4,x2)),
                                   add(mul(3,x),p-2)),
                               add(2,mul(p-1,x)))
            trace -= 0 if discriminant == 0 else 1 if discriminant in squares else -1
    missed = q-len(values)
    assert branches == torsion
    assert (branches>0) == (trace%2==0)
    assert 30*missed == 11*q-4-24*(q%5==1)+15*(trace%2==0)+trace
    return missed,trace

def readout(q,w):
    return 30*w-11*q+4+24*(q%5==1)

if __name__ == '__main__':
    primes = [p for p in range(7,9974) if
              all(p%d for d in range(2,isqrt(p)+1))]
    first = {p:finite_field_test(p,1) for p in primes}
    assert len(first)==1226
    for p in primes[:11]:
        w,a = first[p]
        w2,a2 = finite_field_test(p,2)
        assert a2 == a*a-2*p
        u,v = readout(p,w), readout(p*p,w2)
        decoded = [c for c in (u,u-15) if c*c-c == v+2*p-u]
        assert decoded == [a]
        print(p,w,a,w2,a2)
