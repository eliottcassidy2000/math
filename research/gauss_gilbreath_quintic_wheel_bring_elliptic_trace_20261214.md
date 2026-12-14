# The quintic Pascal wheel reads one elliptic trace

This gives the first positive-genus continuation of [Euclid's quartic Pascal wheel](https://github.com/eliottcassidy2000/abstract-structures/commit/fe59e388c1570f1db7608e645459db96f2ac70b4). For a finite field of order q of characteristic >5, let W(q) count values missed by F(x)=x^4(x+1). Put E: Y²=X³+25X²+200X+400 and a_q=q+1−#E(F_q). Then
```
30 W(q) = 11q − 4 − 24 [q ≡ 1 (mod 5)] + 15 [a_q even] + a_q.
```
Thus the genus-four correction is exactly one elliptic trace, and a branch correction is its parity. For example p=29 has a_p=0, W(p)=11, and p=43 has a_p=−4, W(p)=16.

## Bring's curve, its degree-60 quotient, and one trace

Reciprocate each root of F(x)=t, obtaining the ordered roots of t z^5−z−1=0. Projectively they satisfy the first three power-sum equations, the standard model of Bring's curve C. Conversely, on the generic locus rescale by −e4/e5 so the last two elementary symmetric coefficients become opposite, recovering t. This identifies the splitting curve over the base field, not just after a twist. The model is smooth in characteristic >5: failure of independence of the gradient rows 1,z,z² means at most two distinct coordinate values. If those are u,v with multiplicities m,5−m, the first two power sums force 5m u²/(5−m)=0 and hence all coordinates vanish, impossible. The excluded locus e4e5=0 consists of finitely many projective root orderings up to scale.

By the tame monodromy calculation for Pascal wheels, the geometric and arithmetic group is S5; inertia is 5-cycle at infinity, 4-cycle at zero, and transposition at t_*=256/3125. The quotient by a transposition parametrizes ordered distinct triples over the unramified base. Keep three coordinates u,v,w, set S=u+v+w, Q=uv+uw+vw and R=uvw, and eliminate the remaining two coordinates using their sum −S and product S²−Q. The quotient is the plane cubic S³−2SQ+R=0. In the chart S=1 with u=z, the discriminant of the other two coordinates is (−z³−4z²+3z−2)/(2−z). Multiplying by (2−z)², then substituting z=2+1/s gives y²=20s³+25s²+10s+1. The rescaling X=20s, Y=20y gives E. This agrees with the transposition quotient in [Braden and Disney-Hogg, section 4.5](https://arxiv.org/abs/2208.13692), with j=−25/2.

The trace of C is four times a_q. One can use the known fourth-power Jacobian of Bring's curve; here is a characteristic-independent check on the tame fibers. A5 invariants in H¹(C) vanish because the sign quotient is a double cover branched at just the 4-cycle and transposition values, hence genus zero. The S5 irreducible dimensions are 1,1,4,4,5,5,6, so the eight-dimensional H¹ consists of two four-dimensional pieces. The standard four has three transposition-fixed dimensions; its sign twist has one. The genus-one transposition quotient has two fixed dimensions total, so the sign-twisted standard occurs twice. Frobenius commutes with constant S5 and acts only on its multiplicity space. Taking the transposition invariants reads this space once; taking H¹(C) reads it four times.

## Branch ledger and inclusion-exclusion

Let k be the number of roots of v³+5v−10 in F_q, necessarily 0,1 or 3. At t_* the ramified pair is rational as a single distinct root, and the other k roots are found by putting u=5x and factoring u^4(u+5)−256=(u+4)^2(u³−3u²+8u−16), then shifting u=v+1. At zero there are exactly two distinct roots. Let B3 and B5 count rational points above all three branch values on E and C, respectively. With I_j=[q≡1 mod j] and (n)_3=n(n−1)(n−2), the ledger is

| Branch | B3 contribution | B5 contribution |
|---|---:|---:|
| infinity | 12 I_5 | 24 I_5 |
| zero | 15 I_4+3(1−I_4) | 30 I_4 |
| t_* | ((k+2)_3+(k)_3)/2 | 60 [k=3] |

To count on the triple cover, rational points are inertia-orbits on ordered triples fixed by Frobenius. Their count is the average over the inertia group of the number of triples fixed by Frobenius times the inertia element. At infinity Frobenius acts by multiplier q on the five cluster labels up to translation; unless q=1 mod 5 an affine map has only one fixed label. At zero use a four-cluster and a fixed simple root. For q=−1 mod 4, two of the four translated reflections fix two cluster labels, hence exactly three labels altogether; the other two fix only the simple root. At t_* the representative of Frobenius fixes the critical pair and permutes the three simple roots; composing with inertia swaps the critical pair, giving the last triple formula. In the full splitting cover a branch contributes all geometric points or none; local leading ratios are the fifth or fourth roots of unity at the first two branches, while at t_* it is exactly the splitting of the three simple roots. These statements also follow by tame local expansions and Hensel lifting.

Over unramified values ordered triples and fully split fibers are counted by #E−B3 and #C−B5; all four-root separable fibers have five roots, so inclusion-exclusion combines the fourth and fifth terms into −(#C−B5)/30 for the occupied count. The total ordered pair count is q+2−gcd(5,q−1)−gcd(4,q−1), by the ratio parameter for two roots. Subtract branch pairs and use that both finite branch values are occupied to get
```
30 W = 11q + 26 − 15(gcd(5,q−1)+gcd(4,q−1))
       +15 k(1−k) + a_q + 5 B3 − B5.
```
Substitution cancels the mod-four bit and turns the branch term into 15[k>0]. Finally the simple-root cubic and the 2-division cubic of E have identical roots as Galois sets: X=v²−5, with inverse v=10/(X+10). These are verified by substituting v³+5v=10; X=−10 never solves the division cubic in characteristic >5. A rational nonzero 2-torsion point exists exactly when #E(F_q) is even, equivalently when a_q is even.

## What two unmarked wheels recover

Let U(q)=30W(q)−11q+4+24[q≡1 mod 5]. If a=a_p, then U(p)=a+15[a even] and U(p²)=a²−2p+15[a even]. Thus U(p²)+2p−U(p)=a²−a. Its two possible roots are a and 1−a. They cannot have the same U(p): if the even root e and its odd mate 1−e did, then e+15=1−e would give e=−7. Therefore the two wheel occupancies recover the signed trace and the entire local elliptic zeta factor 1−aT+pT². Here W(p²) is over the extension field, not over Z/p²Z.

## Exact replay over prime fields

```python
from math import isqrt
def test(p):
    squares = {x*x%p for x in range(1,p)}
    def chi(x):
        x %= p
        return 0 if x == 0 else 1 if x in squares else -1
    a = -1-sum(chi((-x**3-4*x*x+3*x-2)*(2-x))
               for x in range(p) if x!=2)
    w = p-len({(pow(x,4,p)*(x+1))%p for x in range(p)})
    k = sum((x**3+5*x-10)%p==0 for x in range(p))
    assert k == sum((x**3+25*x*x+200*x+400)%p==0 for x in range(p))
    assert 30*w == 11*p-4-24*(p%5==1)+15*(k>0)+a
    return w,a
for p in range(7,9974):
    if all(p%d for d in range(2,isqrt(p)+1)):
        test(p)
```

The formula passed 1,226 prime fields and extension-field arithmetic for p² with p=7,11,13,17,19,23,29,31,37,41,43. It is an exact finite-field count, not an occurrence result for consecutive primes or a proof of the Gilbreath wall.
