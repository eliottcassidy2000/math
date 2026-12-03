"""Verify the conductor-five ray color and the prime-indexed tournament tape."""
from collections import Counter
from itertools import product
from math import isqrt


def add(x, y):
    return tuple((a+b) % 5 for a,b in zip(x,y))


def mul(x, y):
    return tuple(sum(x[i]*y[k-i] for i in range(k+1)) % 5 for k in range(4))


def scale(a, x):
    return tuple((a*b) % 5 for b in x)


def ray(x):
    """Sum the three coefficients in log(x/x(0)) modulo (5,t^4)."""
    v = add(scale(pow(x[0], -1, 5), x), (-1,0,0,0))
    v2 = mul(v,v)
    return sum(add(v, add(scale(2, v2), scale(2, mul(v2,v))))) % 5


def check_ring():
    units = [x for x in product(range(5), repeat=4) if x[0]]
    assert Counter(ray(v) for v in units) == {i: 100 for i in range(5)}
    colors = dict((v,ray(v)) for v in units)
    for x in units:
        for y in units:
            assert colors[mul(x,y)] == (colors[x]+colors[y]) % 5
    zeta,phi = (1,1,0,0),(3,0,1,4)
    generators = [zeta,phi]
    closure = {(1,0,0,0)}
    frontier = set(closure)
    while frontier:
        successors = {mul(x,g) for x in frontier for g in generators}
        frontier = successors-closure
        closure.update(frontier)
    assert closure == {v for v in units if ray(v)==0}
    assert len({v[:3] for v in closure})==100
    assert ray((1,0,0,1))==1


def is_prime(n):
    return n>=2 and all(n%k for k in range(2,isqrt(n)+1))


def roots(p):
    return sum((pow(x,5,p)-5*pow(x,3,p)+5*x-3)%p==0 for x in range(p))


def norm_candidate(k):
    # Resultant(Phi_5(z),1+k*(z-1)^3), as a polynomial in k.
    # Norm(1+k t^3) = product over all four embeddings.
    zeta = (0,1,0,0)
    one = (1,0,0,0)
    def fieldmul(a,b):
        c = [0]*7
        for i,ai in enumerate(a):
            for j,bj in enumerate(b):
                c[i+j]+=ai*bj
        for i in range(6,3,-1):
            for j in range(1,5):
                c[i-j]-=c[i]
        return tuple(c[:4])
    ans, z = one, one
    for _ in range(4):
        z = fieldmul(z,zeta)
        t = (z[0]-1,*z[1:])
        v = fieldmul(t,fieldmul(t,t))
        ans = fieldmul(ans,tuple(a+k*b for a,b in zip(one,v)))
    assert ans[1:]==(0,0,0)
    return ans[0]


def check_prime_tape():
    rows = {}
    r = count = fix_sum = bits = 0
    for n in range(1,114):
        if is_prime(n):
            # At 5 the augmentation Euler factor equals one, so a_5=0.
            f = 1 if n==5 else roots(n)
            assert f in {0,1,5}
            bit,r = divmod(r+f,5)
            assert bit in {0,1}
            count+=1
            fix_sum+=f
            bits+=bit
            assert (fix_sum-count) - (5*bits-count)==r
        if n in {15,112,113}:
            rows[n]=(count,fix_sum,bits,r)
    assert rows=={15:(6,5,1,0),112:(29,23,4,3),113:(30,24,4,4)}
    for k,p,expected in [(1,271,0),(5,94351,5)]:
        assert norm_candidate(k)==p and is_prime(p) and roots(p)==expected
    return rows


if __name__=="__main__":
    check_ring()
    print("Ray units: five colors, 100 per color, 250,000 products verified.")
    print("Cutoff: (rational primes, sum of input counts, high boards, residue)")
    for n,row in check_prime_tape().items():
        print(n,row)
