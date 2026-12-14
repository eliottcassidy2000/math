"""Replay the exact lattice in the hard collision count theorem."""
def count(v, e, h, s):
    total = 0
    for w in (-1, 0, 1):
        for j in (-1, 0, 1):
            for y in range(-e, e + 1):
                z = y - e*w
                i = j + (v + 1)*w - h*z
                if abs(i) <= v:
                    total += 2 if (j+s*z)%2 == 0 else 1
    assert total%2 == 0
    return total//2

def chart(n):
    assert n>=3
    if n%4 != 1:
        k, delta = divmod(n-2, 4)
        return 3*k+delta, 3, 0
    if n%3 == 1:
        return (n-1)//12, -1, 0
    m, delta = divmod(n, 9)
    v = {0: 6*m-1, 2: 6*m, 3: 6*m+1, 5: 6*m+2,
         6: 6*m+3, 8: 6*m+4}[delta]
    return v, 3, 1

def centered_ratios(p, x_factors, r):
    # Unit residues of all centered ratios; p is not a factor of X.
    from itertools import product
    fac = [(p,1)] + x_factors
    vals = [tuple(pow(prime, e, r) for e in range(-v,v+1))
            for prime,v in fac]
    from math import prod
    return sum(prod(cs)%r==r-1 for cs in product(*vals))//2

if __name__ == '__main__':
    for n in range(3, 2001):
        v,h,s = chart(n)
        assert v>=1 and count(v,v,h,s)==n, (n,v,h,s)
    # Lagrange's hard-class seed, direct and companion: factor X.
    p=4145178241
    assert p%840 == 1 and p%(131*263)==131*263-1
    left=[[3,1],[345431531,1]]
    right=[[2,1],[3,1],[131,1],[1318441,1]]
    from math import prod, isqrt
    for factors, r, wanted in [(left,131,1),(right,263,3)]:
        assert prod(a**b for a,b in factors)==(p+r)//4
        for a in [p] + [a for a,b in factors]:
            assert a>1 and all(a%d for d in range(2,isqrt(a)+1))
        assert centered_ratios(p,factors,r)==wanted
    print('1998 exact contact-count checks and hard-profile seed (1,3)')
