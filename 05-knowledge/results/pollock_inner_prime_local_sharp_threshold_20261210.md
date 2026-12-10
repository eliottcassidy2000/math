# Sharp large-prime local threshold for the inner Pollock norm–product fiber

Let C(N,P) be a²+b²+c²=N, abc=P. “Distinct” means a²,b²,c² pairwise distinct modulo p. For every prime p≥101 there is a distinct solution over F_p for all N,P **except** N=P=0 when p≡3 mod 4. Every such solution is smooth, so for integer parameters it lifts to Z_p with the same distinct residue squares. The threshold 101 is sharp: (N,P)=(0,4) fails mod 97 even though the projective fiber is good. This is a local theorem about the inner branch of the centered Pollock collision problem, not a rational or integer existence theorem.

## 1. Good fibers: exact finite cutoff

Assume p∤2P(N³−27P²). In homogeneous form the fiber is the smooth (2,3) complete intersection a²+b²+c²=Nd², abc=Pd³; adjunction gives genus four. Smoothness on the affine chart follows because the two gradients in a,b,c could be dependent only at a²=b²=c². At infinity exactly one variable is zero and the other two are nonzero, giving independent gradients. There are at most six rational points at infinity, and at most 36 repeated-square affine points: a repeat u must satisfy u²(N−2u)=P², at most three roots, each with at most 12 signed permutations. All-equal squares are excluded here. Hasse–Weil gives a distinct point for p≥137 since p+1−8√p−42>0.

Below 137, enumerate triples of distinct nonzero squares u,v,w and mark (u+v+w,uvw). This is exactly the correct census: their square roots can be signed to achieve either permitted sign of P, and a distinct triple cannot have P≠0 unless every square is nonzero. The unrepresented good parameters above 67 are precisely
- p=73: N≠0 and P²/N³=44;
- p=79: N≠0 and P²/N³=67;
- p=97: N=0 and (P²)^32=35, e.g. P=4.

There are none at 71,83,89 or any primes 101≤p<137. For N≠0 the invariant P²/N³ determines the scaling class of (N,P) up to the sign of P: if the invariant agrees, the ratio of the two N's is a square and one simultaneous scaling acts on (N,P) by λ² and λ³. For N=0 use the cube class of P² among the nonzero squares.

## 2. Singular fibers with P≠0: an exact conic count

Now p>3 and N³=27P²≠0. Since (N/3)^3=P², the common scale N/3 is a square. Normalize N=3,P=1 by scaling and one sign change. On a dense open set put
```
z = a(b²−c²),                z²=(a²−1)²(a²−4),
w = z/(a²−1),                w²=a²−4,
r = (a+w)/2,                 a=r+r^(-1),
b² = −1/[r²(r²+1)].
```
Consequently the normalization of the entire signed fiber is the smooth conic s²+r²+1=0. The birational map is
```
a = (r²+1)/r,      b = 1/(rs),      c = −r²/s.
```
The conic is irreducible geometrically. Its inverse is r=(a+z/(a²−1))/2 and s=1/(rb) away from a²=1; the excluded locus of the fiber is finite. Thus this is a birational identification on the entire curve, not the selection of just one component. Over F_p the conic has p+1 points.

To count distinct solutions remove three disjoint sectors. At infinity, six smooth points occur iff χ_p(−1)=1. The four all-equal affine nodes have a²=b²=c²=1; over each, the two branches have w²=−3, so exactly eight normalization points are removed iff χ_p(−3)=1. The only other repeated square is u=−1/2 by factoring u²(3−2u)−1=−(u−1)²(2u+1); its remaining square is 4. This removes twelve smooth points iff χ_p(−2)=1. The exact number of distinct unordered square triples in the singular fiber is therefore
```
(p+1 − 6[χ_p(−1)=1] − 8[χ_p(−3)=1] − 12[χ_p(−2)=1])/24.
```
The denominator is the free signed-permutation action preserving the specified product. It is zero at p=5,7,11,13,17,19, exactly one at p=23, and positive thereafter (the crude deletion bound is 26).

## 3. P=0 and integral lifting

If P=0 and N≠0, require c=0 and a²+b²=N. The norm conic has p−χ_p(−1) affine points. At most four are on the axes and at most four have a²=b². Thus for p≥11 there are two nonzero different squares. If P=N=0, the only possibility with distinct squares requires a nonzero a and b with b²=−a², equivalent to p≡1 mod 4. In either solvable P=0 case the gradients are independent (the product's c derivative is ab≠0). In the other sectors the independence criterion is pairwise distinct squares and P≠0. This proves the asserted smooth two-equation Hensel lift.

## 4. Exact replay (finite census)

```python
from itertools import combinations
from math import isqrt
def prime(p):
    return p>1 and all(p%d for d in range(2,isqrt(p)+1))
bad_expected={73:{44},79:{67},97:{('zero',35)}}
for p in range(71,137):
    if not prime(p): continue
    S={t*t%p for t in range(1,p)}
    represented={((u+v+w)%p,u*v*w%p) for u,v,w in combinations(S,3)}
    bad=set()
    for n in range(p):
        for d in S:
            if (n**3-27*d)%p==0 or (n,d) in represented: continue
            bad.add(d*pow(n**3,-1,p)%p if n else
                    ('zero',pow(d,(p-1)//(3 if p%3==1 else 1),p)))
    assert bad==bad_expected.get(p,set()),(p,bad)
```

## 5. Arithmetic side of the two elliptic factors

Euler's E × F³ decomposition can be made by the four degree-four maps: the square-coordinate quotient to E, and the three cyclic permutations of (a,b,c)↦(a²,a(b²−c²)) to F:y²=x(N−x)²−4P². The latter three pullback images are the distinct nontrivial characters of the Klein sign group. With respect to the product and Jacobian principal polarizations, the sum of the four pullbacks has Rosati composite [4] on each factor and zero off-diagonal, by the character projections and f_* f^*=[4]. It is therefore an isogeny of degree 4⁴.

For a rational integer triple with b²≠c², the F-image is provably nontorsion if there is an odd prime of good reduction dividing a(b²−c²): its reduction is nonzero 2-torsion, and at odd good primes the rational torsion injects into reduction. For (a,b,c)=(1,2,3), p=5 is such a witness, so the genus-four Jacobian has rational rank at least three. This rank test is separate from the local solubility table.

## 6. Complete large-prime Z_p criterion

For p≥101 with p≡1 mod 4, the theorem gives a primitive distinct solution for every pair in Z_p². For p≡3 mod 4 and (N,P)≠(0,0), put h=min(floor(v_p(N)/2),floor(v_p(P)/3)), with v_p(0)=∞. Then a Z_p solution exists if and only if N/p^(2h) or P/p^(3h) is a unit. Indeed whenever both reduce to zero, abc=0 modulo p forces a zero coordinate and the anisotropy of x²+y² forces both others zero as well. Hence every solution must divide out one p from all three entries. Iterate h times; after that, another common division is impossible by one of the two valuations. Conversely if one normalized parameter is a unit, lift a distinct residue solution and scale back. For (N,P)=(0,0) at such a prime, (0,0,0) is the only solution, since x²+y²=0 has no nontrivial p-adic solution. In the solvable nonzero cases the constructed p-adic squares are genuinely distinct even if the original, unnormalized residues coincide.
