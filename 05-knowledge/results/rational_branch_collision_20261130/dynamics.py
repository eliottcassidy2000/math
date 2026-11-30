"""Replay the Keller-orbit branch sieve, Collatz congruences and Moore control."""
from itertools import combinations
from math import gcd, isqrt, prod
import subprocess


def check_branch_families():
    # All polynomials are monic at the prime being tested. A supersingular
    # elliptic factor cannot occur inside an ordinary Jacobian, even over Fpbar.
    program = r'''
seed=x^12-33*x^8-33*x^4+1;
target=ellinit([-36,0]);
check(ok,msg)=if(!ok,error(msg));
possible(f,p)={
  my(z=Mod(1,p)*f, genus=(poldegree(f)-1)\2);
  check(poldegree(gcd(z,z'))==0,"bad reduction");
  my(a=ellap(target,p));
  if(a==0,
    my(c=Vec(z^((p-1)/2)), n=#c);
    my(h=matrix(genus,genus,i,j,if(p*i-j>=n,0,c[n-(p*i-j)])));
    if(matdet(h)!=0,return(0)));
  my(L=hyperellcharpoly(z));
  my(pol=polresultant(y^2-a*y+p,subst(L,x,x*y),y),fac=factor(pol));
  for(i=1,matsize(fac)[1],if(poliscyclo(fac[i,1]),return(1)));
  return(0);
};
classes(p,outer)={
  for(i=1,(p-1)/2, if(possible(seed*if(outer,x^2-i^2,x*(x-i)),p),return(1)));
  return(0);
};
{
  forprime(p=11,499,
    if(p%8!=3 && p!=29,next);
    check(possible(seed*x,p)==0,"infinity case");
    print(p," ",classes(p,0)," ",classes(p,1)));
  check(possible(x^3-36*x,11)==1,"supersingular elliptic positive control");
  check(possible(x^3-36*x,29)==1,"ordinary elliptic positive control");
  check(possible(seed*x*(x-1),11)==0,"CRT hostile control");
}
'''
    gp = subprocess.run(['gp', '-s', '200M', '-fq'], input=program, text=True,
                        check=True, capture_output=True)
    if gp.stderr:
        raise RuntimeError(gp.stderr)
    rows = [tuple(map(int, row.split())) for row in gp.stdout.splitlines()]
    primes = [p for p in range(11, 500) if (p % 8 == 3 or p == 29)
              and all(p % n for n in range(2, isqrt(p) + 1))]
    assert [p for p, _, _ in rows] == primes
    assert all(central == 0 for _, central, _ in rows)
    outer_kills = [p for p, _, outer in rows if outer == 0]
    assert outer_kills == [11, 19, 29, 43, 107, 131, 179, 227, 283, 307, 331, 347, 419, 467, 491, 499]
    central_modulus = 265 * prod(primes)
    outer_modulus = 265 * prod(outer_kills)
    print('Keller central/outer mandatory divisors:', central_modulus, outer_modulus)
    print('Outer height lower bound:', 1 + isqrt(outer_modulus))


def collatz_checks():
    def shortcut(n):
        return (3 * n + 1) // 2 if n % 2 else n // 2

    def retraces(n):
        s = 3 * n + 1
        u = s // (s & -s)
        k = 0
        while ((1 << k) * u) % 9 not in (4, 7):
            k += 1
        return ((1 << k) * u - 1) // 3 == n

    retrace_classes = {1, 7, 11, 13, 19, 23, 25, 31, 35, 43, 47}
    assert all(retraces(n) == (n % 48 in retrace_classes) for n in range(1, 961, 2))
    for n in range(48):
        a, b = n, n + 48 * 265
        for _ in range(4):
            assert a % 265 == b % 265 and a % 2 == b % 2
            a, b = shortcut(a), shortcut(b)
        assert a % 265 == b % 265 and a % 2 != b % 2
    assert [n for n in range(265) if (2*n+1) % 265 == 0] == [132]
    for r in (5, 53):
        assert all((n*n+n+1) % r for n in range(r))
    # These CRT hostile controls include all retrace-status combinations, with
    # any pair of residues modulo 48 and any common residue modulo 265.
    assert all(gcd(a,b)==1 for a,b in combinations([48,265,11],2))


def check_petersen():
    vertices = list(map(frozenset, combinations(range(5), 2)))
    neighbors = {x: {y for y in vertices if not x & y} for x in vertices}
    perm = (1, 2, 0, 3, 4)
    def image(x):
        return frozenset(perm[i] for i in x)
    orbits = {frozenset([x, image(x), image(image(x))]) for x in vertices}
    stars = 0
    hexagons = set()
    for orbit in orbits:
        if len(orbit) == 1:
            continue
        middles = set()
        for x, y in combinations(orbit, 2):
            (middle,) = neighbors[x] & neighbors[y]
            middles.add(middle)
        if len(middles) == 1:
            stars += 1
        else:
            assert len(middles) == 3 and not orbit & middles
            hexagon = frozenset(middles) | orbit
            assert all(len(neighbors[x] & hexagon) == 2 for x in hexagon)
            hexagons.add(hexagon)
    assert (stars, len(hexagons)) == (1, 1)
    for fixed, degree, stars, hexes in [(1,0,19,532), (10,3,180,450)]:
        assert fixed*(57-degree) == 3*stars
        assert (3250-fixed) == 3*stars + 6*hexes


if __name__ == '__main__':
    check_branch_families()
    collatz_checks()
    check_petersen()
    print('Collatz residues and Petersen controls passed.')
