"""Reconstruct the two-port chain families and certify their Fermat obstruction."""
from functools import lru_cache
from itertools import combinations, product
from math import comb, isqrt


QUOTIENT = (190,220,248,240,96,194,129,16)
CAROUSEL = 2
SEVEN_PROFILE = (0,25,234,954,2160,2880,2160,720)
POWER_RESIDUES = {(1 + pow(2,k,65535)) % 65535 for k in range(16)}
REPRESENTATIVES = range(1,266)


def bi_exponential(y,z):
    q, x = QUOTIENT, CAROUSEL
    outsiders = ((1 << len(q))-1) ^ (1<<x) ^ (1<<y) ^ (1<<z)

    def cap(slot, other):
        # Between successive copies, a predecessor and a successor are needed.
        # One of these two kinds of neighbors excludes the other repeated slot.
        direction = q[slot] >> other & 1
        return 1 + sum(7 if t == x else 1 for t in range(len(q))
                       if t not in (slot,other) and (q[slot] >> t & 1) != direction)

    @lru_cache(None)
    def words(mask,nx,ny,nz,last):
        if mask == nx == ny == nz == 0:
            return 1
        adj = q[last] if last >= 0 else (1 << len(q))-1
        choices, value = mask & adj, 0
        while choices:
            bit = choices & -choices
            value += words(mask ^ bit,nx,ny,nz,bit.bit_length()-1)
            choices ^= bit
        if nx and adj >> x & 1:
            value += words(mask,nx-1,ny,nz,x)
        if ny and adj >> y & 1:
            value += words(mask,nx,ny-1,nz,y)
        if nz and adj >> z & 1:
            value += words(mask,nx,ny,nz-1,z)
        return value

    coefficients = {}
    for j,k in product(range(1,cap(y,z)+1),range(1,cap(z,y)+1)):
        covers = sum(SEVEN_PROFILE[i]*words(outsiders,i,j,k,-1) for i in range(1,8))
        if not covers:
            continue
        for s,t in product(range(1,j+1),range(1,k+1)):
            change = (-1)**(j+k-s-t)*comb(j,s)*comb(k,t)
            coefficients[s,t] = coefficients.get((s,t),0) + covers*change
    return {pair:c for pair,c in coefficients.items() if c}


def evaluate(coefficients,a,b,modulus):
    return sum(c*pow(i,a,modulus)*pow(j,b,modulus)
               for (i,j),c in coefficients.items()) % modulus


def passing_lengths(coefficients):
    """Use modular product tables, retaining both thresholds of the exponents."""
    bases = sorted({v for pair in coefficients for v in pair})
    bs = sorted({j for i,j in coefficients})
    nmax = max(REPRESENTATIVES)
    small = {i:[pow(i,n,1024) for n in range(nmax+1)] for i in bases}
    by_b = {j:[(i,c) for (i,k),c in coefficients.items() if k==j] for j in bs}
    rows = [tuple(small[j][b] for j in bs) for b in REPRESENTATIVES]
    survivors = []
    for a in REPRESENTATIVES:
        weights = [sum(c*small[i][a] for i,c in by_b[j]) % 1024 for j in bs]
        for b, row in zip(REPRESENTATIVES,rows):
            if sum(c*v for c,v in zip(weights,row))%1024 == 1:
                if evaluate(coefficients,a,b,65535) in POWER_RESIDUES:
                    survivors.append((a,b))
    return survivors


def hamilton(adj):
    """Independent ordinary path count on the unexpanded 14-vertex board."""
    n = len(adj)
    values = [[0]*n for _ in range(1<<n)]
    for i in range(n):
        values[1<<i][i] = 1
    for mask, endcounts in enumerate(values):
        for i,num in enumerate(endcounts):
            if num:
                avail = adj[i] & ~mask
                while avail:
                    bit = avail & -avail
                    values[mask|bit][bit.bit_length()-1] += num
                    avail ^= bit
    return sum(values[-1])


def physical_board():
    labels = [(CAROUSEL,i) for i in range(7)] + [(i,0) for i in range(8) if i!=CAROUSEL]
    return [sum(1<<j for j,(y,k) in enumerate(labels)
                if ((k-h)%7 in (1,2,3) if x==y==CAROUSEL else QUOTIENT[x]>>y&1))
            for x,h in labels]


if __name__ == '__main__':
    assert hamilton(physical_board()) == 7*65537
    single = {}
    exceptions = []
    for y,z in combinations([v for v in range(8) if v!=CAROUSEL],2):
        co = bi_exponential(y,z)
        assert sum(i*j*c for (i,j),c in co.items()) == 65537
        for slot,position in ((y,0),(z,1)):
            p = {}
            for ij,c in co.items():
                base = ij[position]
                p[base] = p.get(base,0) + ij[1-position]*c
            p = {i:v for i,v in p.items() if v}
            assert slot not in single or single[slot] == p
            single[slot] = p
        survive = passing_lengths(co)
        assert (1,1) in survive
        for a,b in set(survive)-{(1,1)}:
            exceptions.append((y,z,a,b))
            assert {evaluate(co,m,n,2048) for m in (a,a+256) for n in (b,b+256)} == {1025}
    assert exceptions == [(3,6,229,122)]
    print("Only extra representative before the 2048 test:",exceptions)
    for j,p in sorted(single.items()):
        print("Port and coefficients at bases 1,2,3,4:",j,[p.get(i,0) for i in range(1,5)])
    for j,n,want in ((0,2,186037),(0,4,909037),(7,5,876137),(7,11,55348457)):
        v = sum(c*i**n for i,c in single[j].items())
        assert v == want and v>1 and all(v%k for k in range(2,isqrt(v)+1))
        print("Realized symmetric prime quotient:",j,n,v)
