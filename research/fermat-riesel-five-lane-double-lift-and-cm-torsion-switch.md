# The five-lane double lift and the square–hexagonal 3→5 switch

## Exact finite Riesel result

Use the *whole* bank of primes whose order of 2 divides the prescribed period. One prime marks one exponent class (n=a_pmod d_p), where (d_p=\operatorname{ord}_p(2)) and (k\equiv 2^{-a_p}\bmod p) makes that class divide (k2^n-1). Using all primes is harmless for maximal coverage, but below the count refers to full phase vectors, not to all coefficients with arbitrary prime supports. The maximum cover sizes are 18/20, 39/40, and 80/80. Period 80 as an available covering period is already in the [Zsigmondy-wheel archive](https://github.com/eliottcassidy2000/math/commit/b5e79967755c60fcd7fdd3ed0183a6e5e475a8b8). The additional results here are the exact two-lift classification and count, and the least odd CRT representative of this full bank.

| prime | 3 | 5 | 11 | 31 | 41 | 17 | 61,681 | 257 | 4,278,255,361 |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| order | 2 | 4 | 10 | 5 | 20 | 8 | 40 | 16 | 80 |

Completeness follows by factoring (2^{20}-1=3\cdot5^2\cdot11\cdot31\cdot41), (2^{20}+1=17\cdot61681), and (2^{40}+1=257\cdot4278255361). Trial division to the integer square roots and direct powering verify the primes and orders.

Normalize the order-2 guard to the even shore by translation. If the order-4 guard is even too, the order-10, order-5 and order-20 guards hit at most (2+2+1) odd sites in period 20. In period 40 there are then at least ten holes before the order-8 guard (which can hit at most five) and order-40 guard (one).

Otherwise the order-4 guard covers one odd residue class mod 4; let (X) be the other, of size five mod 20. The order-10 and order-5 guards each hit at most one member of (X), so at least three of its five lanes remain. The order-20 guard removes at most one lane; the 18/20 bound is sharp by choosing three different lanes for those guards. On the 40-board each remaining lane has two lifts, opposite modulo 8. The order-8 guard can remove one lift in each lane, never both. The order-20 and order-40 guards then remove at most one lane and one lift, respectively. Thus at least one of the five lanes remains open, and 39/40 is sharp.

For equality at period 40, choose: the odd class for the order-4 guard (2); two different lanes for the order-10 and order-5 guards (5 and 4); which half survives the order-8 guard (2); the lane for the order-20 guard (3); and the lift removed by the order-40 guard (2). These choices are necessary and independent: **480 normalized 39/40 banks**.

On lifting to 80, the order-16 guard can remove at most one of the two lifts of any old hole (the lift difference is 40, not 0 modulo 16). The order-80 guard covers just one site. Therefore a complete 80 cover must come from a 39/40 bank. Conversely, either choice of lift for the order-16 guard forces the other lift for the order-80 guard. That gives **960 normalized or 1,920 named phase vectors**, or 24 translation orbits (the order-80 phase makes translation free).

A small CRT enumeration gives the least positive odd representative
`200780288491301685883`, phases `[0,1,9,0,3,3,7,15,71]` in the table order. The modulus is `241785163922925834941235`. This is not a lower bound for the least Riesel number: it only minimizes an explicitly restricted bank, and the known 24-clock yields a much smaller coefficient. The recorded minimizing coefficient exceeds every guard prime already at (n=0), so divisibility yields proper factors.

### Reproduce the count and CRT minimum (Python 3.8+)

```python
from math import isqrt, prod
P = [3,5,11,31,41,17,61681,257,4278255361]
D = [2,4,10,5,20,8,40,16,80]
for p,d in zip(P,D):
    assert all(p%j for j in range(2,isqrt(p)+1))
    assert pow(2,d,p)==1 and all(pow(2,j,p)!=1 for j in range(1,d))
M=prod(P)
W=[(M//p)*pow(M//p,-1,p) for p in P]
best=(2*M,[])
seen=set()
for a in (1,3):
    X=[x for x in range(20) if x%4==(a+2)%4]
    for i in X:
      for j in set(X)-{i}:
       for q in set(X)-{i,j}:
        for rg in (X[0]%8,(X[0]+20)%8):
         V=[x+20 if x%8==rg else x for x in sorted(set(X)-{i,j,q})]
         for z,h in (V,V[::-1]):
          for e in (0,40):
           base=[0,a,i%10,j%5,q,rg,z,(h+e)%16,h+40-e]
           for s in (0,1):
            A=tuple((r+s)%d for r,d in zip(base,D))
            assert all(any(n%d==r for d,r in zip(D,A)) for n in range(80))
            assert A not in seen
            seen.add(A)
            k=sum(w*pow(2,-r,p) for w,r,p in zip(W,A,P))%M
            if k%2==0:
                k+=M
            best=min(best,(k,A))
assert len(seen)==1920
assert best==(200780288491301685883,(0,1,9,0,3,3,7,15,71))
```

## A separate exact 3→5 switch: square and triangular lattices

The square torus \(E_i=\mathbf C/(\mathbf Z+i\mathbf Z)\) has the quarter turn (J) with polynomial (X^2+1). The triangular torus \(E_\omega\), whose Voronoi cells are hexagons, has the rotation (R:z\mapsto\omega z) with polynomial (X^2+X+1). On the projective set of cyclic order-(p) subgroups their orbit sizes are:

| torsion | square quarter-turn | triangular third-turn |
|---|---|---|
| (p=3) | (2+2) | (1+3) |
| (p=5) | (1+1+2+2) | (3+3) |

In the integral lattice bases the matrices are `[[0,-1],[1,0]]` and `[[0,-1],[1,-1]]`. At 3 the first has no eigenline and the second has one repeated eigenvalue, with one eigenline because it is nonscalar. At 5 the first has the two distinct eigenvalues ±2 and the second polynomial is irreducible. This supplies actual 3→5 symmetry switching rather than counting diagrams with the same small integers.

On a square invariant 5-line (H=\langle P\rangle), direct an edge from (x) to (x+P) and (x+2P). The tournament automorphisms are exactly the translations: an automorphism fixing (0) must fix both its out-neighbors and both its in-neighbors, because each pair has an internal directed edge. Its ordinary group tower is (C_5\to C_4\to C_2\to1). Multiplication by 2 is not a tournament automorphism. On the underlying complete graph, it exchanges the step-1 and step-2 pentagons. Taking unordered pairs of (H) as vertices and disjointness as adjacency gives (KG(5,2)), the Petersen graph: the two pentagons of pairs are joined by a perfect matching. The square quarter-turn is thus a genuine symmetry of the Petersen lift and swaps its two pentagons. Reachability, by contrast, is indiscrete because the directed step-1 cycle visits every vertex. The discrete topology alone has full symmetric group and cannot see the arcs either. The tournament in between is a marked relation, not itself an intermediate topology. On the Riesel board the topology generated by the guard sets really is intermediate: its specialization preorder is inclusion of incidence fingerprints (up to the convention for which way the preorder is written), so preserving that topology may still forget the names of the guards.

The 5-torsion section remembers a winding modulo 5, not the whole knot. The primitive slopes ((2,11)) and ((7,11)) mark the same five points in the same order, on one of the square invariant lines, but the [torus-knot genus formula](https://www.cambridge.org/core/services/aop-cambridge-core/content/view/649DF174B9C1828AEC62B3AF06CC23FE/S1446788715000166a.pdf#page=2) gives genera 5 and 30. Keep the integral pair when the knot matters. See also the [integral winding / Golay projection archive](https://github.com/eliottcassidy2000/math/commit/228fa8278e3997e7e8dfe2d1b2709e57a691b43c).

## What transfers from the tilings

The [126-piece hexagon](https://github.com/FreemanSlaughter/perfect-mondrian/tree/main/hexagon) needs three rhombi assembled with disjoint shape inventories; fewer pieces and a smaller side are separate objectives. The [42-piece four-way joint](https://github.com/FreemanSlaughter/perfect-mondrian/tree/main/four-way-junction) takes the [24-piece core](https://github.com/platers/mondrian-problem), adds a strip, and uses the *named* boundary equality ((24/25)(5/24)=1/5). The abstract transfer is to keep the interface label and check it after lifting. In the 40→80 board it is the named pair (h,h+40), not a total area or a count of holes on a quotient. For the square/hexagonal comparison the same method marks which cyclic subgroup and which winding are used. See also the [primitive hexagon-profile archive](https://github.com/eliottcassidy2000/math/commit/14e53cfae77274d42adc24d3460e4fe3afe1eb6f). No claim that a Mondrian layout proves Riesel minimality, that the knot model is a Collatz reduction, or that the finite geometry models arithmetic Frobenius is made.
