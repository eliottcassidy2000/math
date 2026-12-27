"""Finite inequalities only. Standard library, run without -O."""
from fractions import Fraction as Q
from itertools import product


def setup(h):
    q = 3250-h
    a = 3135-h
    lam = 225+3024*q
    assert (q-226)*lam > 3024*(a-2)**2
    assert (q-225)*lam > 3024*(a-1)**2
    assert q*lam-3250*a*a-2*a*115*h == 4*h*h+225*h
    assert 4*h*(h-1) < 12*(a+1)
    assert 2*a+111*h > 115*h+4
    assert 4*h*h+225*h < 55*112**2


def real_rank(n):
    def cost(p,k):
        v = max(0,57-k)
        return p*v*(v-1)
    return min(cost(p,k)+cost(k,p) for p in range(1,n)
               for k in range(1,n+1-p))


def basic(s,f,m,r):
    a = max(m, (115-f-r)/Q(2))
    return s*(56-r+(a-1)**2)


def alternatives(f,s,m):
    # Every class outside the largest has size at most s.
    t = f-s
    r0 = min(t,max(Q(min(s,t),2), min(s,4*m+1)))
    outside = basic(t,f,m,r0)
    if s <= 4*m+1:
        yield 'half', outside + basic(s,f,m,s-1)
    d = 3
    while 4*(s-1) > d*d*(4*m+1):
        d += 1
    r = Q(s,2)
    a = max(m,(115-f-r)/2,57-t-r-(s-1-r)/(d-1))
    pivot = 57-t-r
    v = max(a,min(1+Q(d-3,2),pivot))
    lower = s*(56-r+(v-1)**2+(d-3)*max(0,pivot-v))
    if d >= 5:
        v = max(Q(3,2),m,(115-f-r)/2)
        alt = s*(113-2*r+(v-1)**2-v-Q(t,2))-Q(t*t,16)-Q(t*(t-1),2)
        lower = max(lower,alt)
    yield 'paired', outside+lower


def sweep(h):
    best = {}
    count = 0
    for f,m in product(range(1,h+1),range(1,7)):
        for s in range(1,f+1):
            for name,lower in alternatives(f,s,m):
                count += 1
                excess = lower+(h-f)*m*(m-1)-h*(h-58)
                row = (excess,f,s,m)
                if name not in best or best[name] > row:
                    best[name] = row
    print('h',h,'cases',count)
    for name,(gap,f,s,m) in sorted(best.items()):
        print(name,'least excess',gap,'at f s m',f,s,m)
    return min(row[0] for row in best.values())


if __name__ == '__main__':
    for h in range(72,92):
        setup(h)
    print('Rectangular sign normalization h=72..91')
    lower = real_rank(91)
    assert lower > 91*(91-58)
    print('Real null vector cost at least',lower,'budget',91*(91-58))
    assert sweep(91)>0
    assert sweep(92)<=0
