"""Test the 51 prescribed endpoint pairs by the cyclic three-block cover kernel."""
from collections import Counter
from functools import cache
from itertools import product
from math import comb, gcd
from pathlib import Path

E = 2**60*(2**61-1)


@cache
def slots(n, optional, required):
    """Ways to put n linearly ordered sites in slots, filling every required slot."""
    return sum((-1)**(required-i)*comb(required,i)*(optional+i)**n for i in range(required+1))


@cache
def cyclic_w(a,b,c):
    values = []
    for q in range(1,7):
        count = 0
        for i in range(q+1):
            for r in range(i,min(a,b,c)+1):
                multiplier = comb(q,i)*comb(q+r-i-1,r-i)
                count += multiplier*slots(a,q-i,r)*slots(b,q-i,r)*slots(c,q-i,r)
        values.append(count)
    return tuple(values)


def linear_form(row):
    return tuple(sum((-1)**(r-q)*comb(r,q)*row[r-1] for r in range(q,7)) for q in range(1,7))


def cases():
    for line in Path(__file__).with_name("cases.txt").read_text().splitlines():
        if not line or line.startswith("#"):
            continue
        row = list(map(int, line.split()))
        key = tuple(row[:4])
        n, sign, residue, modulus = row[4:8]
        yield key, n, sign, residue, modulus, (linear_form(row[8:14]), linear_form(row[14:]))


def determinant(a,b):
    return a[0]*b[1]-a[1]*b[0]


@cache
def direct(a,b,c):
    return sum(slots(a,0,r)*slots(b,0,r)*slots(c,0,r)//r for r in range(1,min(a,b,c)+1))


def partitions(n):
    for a in range(1,n//3+1):
        for b in range(a,(n-a)//2+1):
            yield a,b,n-a-b


@cache
def image(forms,widths):
    values = cyclic_w(*widths)
    return tuple(sum(x*y for x,y in zip(row,values)) for row in forms)


def in_cone(points,rhs):
    if min(rhs)<0 or any(x%2 for x in rhs):
        return False
    rhs = (rhs[0]//2,rhs[1]//2)
    if not points: return rhs==(0,0)
    signs = [determinant(v,rhs) for v in points]
    if min(signs)>0 or max(signs)<0: return False
    anchor = points[0]
    # Hermite reduction: (g,z) in the lattice, and all residual columns are vertical.
    g,z = anchor
    for x,y in points[1:]:
        if x % g == 0: continue
        d=gcd(g,x)
        t=pow(x//d,-1,g//d)
        z=(d-t*x)//g*z+t*y
        g=d
    if rhs[0]%g: return False
    vertical=gcd(*(y-(x//g)*z for x,y in points))
    residual=rhs[1]-(rhs[0]//g)*z
    return residual%vertical==0 if vertical else not residual


@cache
def path_bound(n):
    exact = (1,1,1,3,5,15,45,189,661,3357,15745)
    if n < len(exact):
        return exact[n]
    return min(comb(n,k) * exact[k] * path_bound(n-k) for k in range(1,11))


@cache
def cycle_bound(n,length):
    """Bound the number of directed cycles of one size, throughout an n-site tournament."""
    if length == 3:
        return n*(n-1)*(n+1)//24 if n%2 else n*(n-2)*(n+2)//24
    if (n,length) == (7,5):
        return 42
    if n == length:
        return {5:3,7:24,9:249}.get(n,path_bound(n)//n)
    return min(comb(n,t) * cycle_bound(t,length)//comb(n-length,t-length)
               for t in range(length,n))


def cycle_types(n, smallest=3):
    yield ()
    for length in range(smallest,n+1,2):
        for tail in cycle_types(n-length,length):
            yield (length,)+tail


@cache
def packing_bound(n, cycle_type):
    if not cycle_type:
        return 1
    return min(cycle_bound(n,length) * packing_bound(n-length,cycle_type[:i]+cycle_type[i+1:])
               //cycle_type.count(length) for i,length in enumerate(cycle_type))


@cache
def card_cap(n,j):
    return min(path_bound(n),sum((1<<len(t))*packing_bound(n,t) for t in cycle_types(n)
                                 if n-sum(t)+len(t)==j))


@cache
def join_cap(n,j,bound):
    if n==0:
        return int(j==0)
    # A nonsingleton strong component has order >=3. Order three has a
    # threefold automorphism, and therefore cannot be a shared module here.
    return max(sum(card_cap(k,r)*join_cap(n-k,j-r,bound)
                   for r in range(1+(k+1)%2,min(k,j)+1,2))
               for k in [1]+list(range(4,min(n,bound)+1)))


@cache
def least_rank(n,bound):
    if n == 0:
        return 0
    return min(1+(k+1)%2+least_rank(n-k,bound)
               for k in [1]+list(range(4,min(n,bound)+1)))


def domain(widths,forms,bound=None):
    rows = [range(1+(w+1)%2 if bound is None else least_rank(w,bound), w+1, 2) for w in widths]
    return [(rank,image(forms,tuple(sorted(rank)))) for rank in product(*rows) if rank!=widths]


def allowed(columns, widths, rhs, bound=None):
    # After subtracting the compulsory highest term and dividing by two,
    # each further below-top block contributes one more factor of two.
    lattice = []
    for rank,v in columns:
        factor = 2**(sum(a<b for a,b in zip(rank,widths))-1)
        lattice.append(tuple(factor*x for x in v))
    if not in_cone(lattice,rhs):
        return False
    if bound is None:
        return True
    caps = [(v,join_cap(widths[0],i,bound)*join_cap(widths[1],j,bound)*join_cap(widths[2],k,bound))
            for (i,j,k),v in columns]
    for normal in [(1,0),(0,1),*{v for v,w in caps}]:
        scores = [determinant(normal,v)*w for v,w in caps]
        if not sum(min(0,x) for x in scores)<=determinant(normal,rhs)<=sum(max(0,x) for x in scores):
            return False
    return True


def main():
    total = Counter()
    surviving_cases = set()
    for key,n,sign,residue,modulus,forms in cases():
        targets = E-sign,E+sign
        for widths in partitions(n):
            total['chart/width triples'] += 1
            baseline = image(forms,widths)
            if direct(*widths)%modulus == residue:
                total['transitive cycle matches'] += 1
                total['transitive exact pairs'] += baseline==targets
            rhs = tuple(x-y for x,y in zip(targets,baseline))
            if min(rhs)<0 or not allowed(domain(widths,forms),widths,rhs):
                continue
            total['unrestricted widths left'] += 1
            surviving_cases.add((key,n,sign))
            assert not allowed(domain(widths,forms,11),widths,rhs,11)
    print(dict(total))
    print('unrestricted chart/size cases:',len(surviving_cases))
    print('remaining chart/width triples with internal SCC sizes at most eleven: 0')
    assert total['chart/width triples']==6383 and total['transitive cycle matches']==746
    assert total['transitive exact pairs']==0 and total['unrestricted widths left']==274
    assert len(surviving_cases)==11


if __name__=='__main__':
    main()
