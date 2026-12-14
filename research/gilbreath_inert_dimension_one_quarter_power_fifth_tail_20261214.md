# A quarter-power fifth tail from the inert-prime linear sieve

**Theorem.** For every fixed (0<ε<1/4), every sufficiently large ([X/2,X]) contains (≫ε √ X/log X) even full-gap caps (B) with an admissible word of
$$
  2B+Ωε(B^{1/4-ε})
$$
successive cold comparisons (full gap differences exactly 2), then a first hot **downward** jump of 8 (half-difference 4). This is wheel admissibility, not occurrence on consecutive primes. The improvement over the previous [unspecified power](https://github.com/eliottcassidy2000/abstract-structures/blob/2fa4809f888a2bff5fafa9d37de32e87f37fdf30/cards/marked-ray-escape/gilbreath-polynomial-fifth-tail-by-collision-sieve.md) is to sieve only the incompatible, inert-prime collisions, obtaining dimension exactly one. An independent improvement is that a sieve cutoff (z) pays for a fifth tail of length ((1/2-o(1))z), rather than treating every appended address as a new hole.

## The discrete chart

Use [Gauss's parabolic norm](https://github.com/eliottcassidy2000/math/blob/6bdfe915d10ef4de0b884562244b78d9273b1428/research/gilbreath_parabolic_norm_equal_ramps_logarithmic_fifth_tail_20261214.md):
$$
 b=1+t(t-1)/2,;  
 8b^2-3=(t^2+1)^2+(t^2-2t+2)^2.
$$
The two square roots in this sum have sum (4b-1), so an inert prime dividing this norm would divide both roots and hence 5; impossible. Also (4b^2+1) has no inert prime divisor. Put (L=2(b^2-1)), (E=2b^2). Take two copies of the full-gap mountain ((2,4,…,2b,2b-2,…,4)). Their prime-label offsets lie in four charts
$$
  Q,;  E-Q,;  L+Q,;  L+E-Q,;   Q=j(j+1).
$$
Then append (2,4,…,2k), followed by (2k-8). The extra offsets lie in (2L+j(j+1)) for (1≤ j≤ k), with the final hot point (2L+k(k+1)+2k-8). There are (4b-5+k=2B+k-5) cold comparisons and (B=2b) if (4<k<b).

Comp≤ting the square on (j(j+1)) gives the signed centers
$$
 -1/4,;  E+1/4,;  L-1/4,;  L+E+1/4,;  2L-1/4 .
$$
Among the first four, their opposite-center differences, up to sign and a factor (1/2), are (4b^2+1,5,8b^2-3). The *additional* opposite collision with chart five can occur only at primes dividing 5 or
$$
 F(t)=4b^2-9=(t^2-t-1)(t^2-t+5).
$$
At split primes even opposite charts with the same center coincide as sets, so there is no incompatible collision.

For a fixed large (K_0), take (t) a multip≤ of the odd primorial through (K_0). At these small primes (b ≡ 1), (L ≡ 0), so the fifth chart is already present and the entire five-chart union is just (Q ∪ (2-Q)). It has at least two holes for (p ≥ 17) by the two-character estimate below. Check (p=3,5,7,11,13) with (k ≡ 5005 mod  {15015}), which gives (k ≡ 1 mod 3) and (k ≡ 0 mod {5,7,11,13}). The single hot point does not fill the wheel. At 2 all offsets are even.

## Pay for newly occupied holes, not for all labels

For (m) distinct compatible signed centers, expand the hole indicator as a product of (m) half-character factors, with at most (m) zero-center corrections. The [squarefree Weil bound](https://pmc.ncbi.nlm.nih.gov/articles/PMC1079093/) gives (p/2^m+O(√ p)) holes uniformly for (m≤5). For (m=2) the explicit lower bound (p/4-√ p/4-2>1) for (p ≥ 17) suffices. Thus through (z), outside the fixed small wheel, it is enough to exclude inert factors of (F(t)). The fifth comp≤te chart is then safe, even after adding the hot point.

For (p>z) keep only the (m≤4) distinct compatible old centers and test exactly the (k) furnished fifth offsets. Write each old hole requirement as (χ(x-c_i)=σᵢ), with zeros excluded. Substituting (x=2L+j(j+1)), each center different from the fifth center gives a squarefree quadratic in (j); quadratics for distinct centers have disjoint roots over the algebraic closure. A center coinciding with the fifth contributes the character of a square. It either prevents every fifth offset from filling an old hole, or can be dropped from the requirements. Therefore the number of *new* residues among the (k) offsets is at most
$$
 k/2^{m-1}+O(p^{3/4}) ;  (k<p).
$$

Here is an elementary comp≤tion of the incomp≤te estimate using only the same pure Weil bound. For every nonempty subset of the noncoincident centers let (G) be the product of their quadratics, of degree at most 8. It is squarefree. For (0<h<p), the roots of (G) cannot form a set invariant under translation by (h): every nontrivial translation has orbits of size (p), but the set has fewer than (p) roots. Hence (G(j)G(j+h)) is not a square, and its comp≤te character sum is (O(√ p)), with at most 16 zero or repeated-root corrections. Average the sum on an interval (I) over shifts (0≤h<H), losing (O(H)) at its ends. Cauchy--Schwarz, extending the square norm to all (j in Fₚ), bounds it by
$$
 O(H + (√p/H) √(Hp + H²√p)) = O(p^(3/4)) for H = ⌊√p⌋.
$$
Expand the substituted indicator and account for the bounded number of roots to obtain the displayed upper bound. Counting repeat residues as distinct only overcharges the new holes.

Choose (k ≡ 5005 mod {15015}) as large as possible with (k≤ z/2-z^{7/8}). For (z<p≤32k), subtracting the new-residue upper bound from the old-hole lower bound leaves
$$
 (p-2k)/2^m-O(p^{3/4})>1
$$
for all sufficiently large (z), including every opposed collision prime. For (p>32k) the elementary bound (p/16-O(√ p)>k+1) suffices. A hole survives the single hot endpoint in both ranges. This is the ((1/2-o(1))z) tail claim.

## Dimension one and the exponent

Write (t=M n), where (M) is the fixed odd primorial through (K_0). For primes (p>K_0), the change (n ↦ t) is invertible. Only primes (p ≡ 3 mod 4) are sieved. The number of excluded residue classes modulo (p), extended to all primes by zero on the split primes, is exactly
$$
 ρ(p)=\frac{1-χ_{-4}(p)}2((2+χ_5(p)+χ_{-19}(p))).
$$
Indeed 5 and (-19) are the two discriminants, and the quadratics have no common root outside the primes dividing 6. The constant term is 1, and all other terms are nonprincipal fixed Dirichlet characters. The prime number theorem for fixed progressions and partial summation give the dimension-one product condition and (V(z) ≍ 1/log z).

In an (n)-interval of length comparable to (T), CRT counts the bad classes for each squarefree (d) by interval length times ρ(d)/d, with additive error O(ρ(d)). The aggregate error through level (D) is (O(Dlog^3 D)), since (ρ(d)≤4^{ω(d)}≤ d_4(d)). Use the [dimension-one lower Rosser--Iwaniec sieve](https://www.impan.pl/shop/publication/transaction/download/product/102606?download.pdf) with (D=T^{1-2ε}) and (z=T^{1/2-2ε}). The ratio (log D/log z>2) is fixed, so the lower sieve has a positive main term (≫ε T/log T), dominating the error. The (n)-interval corresponding to (X/2 ≤ B=(Mn)^2-Mn+2 ≤ X) has (T ≍ √ X) and distinct (n) give distinct caps. Thus (k ≍  z ≍ _ε B^{1/4-ε}), with at least the asserted count of caps.

The same local argument, without the lower sieve, also gives an explicit CRT-only bound (2B+(1/4-o(1))log B) along infinitely many caps: choose (z=(2+o(1))k) with (z-2k≫ k^{3/4}), put (t) equal to the odd primorial through (z), and use the prime number theorem. Here (log B=(2+o(1))z).

Archive inputs: [Pell-norm separation](https://github.com/eliottcassidy2000/abstract-structures/commit/465b27686de6a130f88fd488e9bf475b74e473be) retains the forbidden *opposite* center collisions; [signed quadratic Pascal seams](https://github.com/eliottcassidy2000/abstract-structures/commit/10536629d96c3f4a464b0f3d76c8ec4646c350f8) motivates measuring joint signed constraints instead of charging each point; [the pulse staircase](https://github.com/eliottcassidy2000/abstract-structures/commit/e761056754687a07c15fbaaa3c587b20a231903c) distinguishes interior cancellation from the first new boundary pulse.

## Small-wheel and finite-seed replay (Python 3)

```python
from math import isqrt, gcd
def primes(N):
    return [p for p in range(2, N + 1)
            if all(p % d for d in range(2, isqrt(p) + 1))]
def chart(b, k, p, complete_last=False):
    L, E = 2*b*b-2, 2*b*b
    Q = {j*(j+1) % p for j in range(p)}
    seen = {y % p for q in Q for y in (q,E-q,L+q,L+E-q)}
    if complete_last:
        seen |= {(2*L+q) % p for q in Q}
    else:
        seen |= {(2*L+j*(j+1)) % p for j in range(1,k+1)}
    seen.add((2*L+k*(k+1)+2*k-8) % p)
    return seen
assert all(len(chart(1,5005,p,True)) < p for p in (3,5,7,11,13))
# A smaller concrete illustration: 2B+9 cold before a downward full-gap jump of 8.
b,k,x,y = 240976,14,167669,660638
assert 8*b*b-3 == x*x+y*y and gcd(x,y) == 1
assert 2*b == 481952 and 4*b-5+k == 963913
assert all(len(chart(b,k,p)) < p for p in primes(800) if p > 2)
# For p>800, p/16-17*sqrt(p)/16-4 > 15 and increases;
# primitive x,y and 4*b*b+1 protect all opposed old centers.
assert 800-16*(4+k+1) > 0
assert (800-16*(4+k+1))**2 > 17**2*800
```

## A concrete 112-step bonus with the upward hot endpoint

Take b=3,231,614, k=117 with hot full gap 2k+8 rather than 2k−8. Then B=6,463,228 admits **12,926,568 cold comparisons**. The norm has primitive coordinates (999734,9085547). The same proof by direct wheel checks through 3000 and the four-chart hole count above 3000 verifies the seed. It also lifts to ≫√X caps up to X, with the bonus held at 112, by [Ramanujan's fixed-coordinate shear](https://github.com/eliottcassidy2000/math/blob/d8c5ab8aa8397eacf7a0760e00e5056f8c461256/research/ramanujan_gilbreath_short_fifth_ramp_quadratic_cap_spacing.md).

Set A=4b−x−y=2841175, C=4b+x+y=23011737, and v=x−y=−8085813, with AC−v²=6. Replace v by v+Ah and C by C+2vh+Ah², taking h a multiple of eight times the primorial through 3000. This preserves b and its norm coordinates modulo every small odd prime. If an inert prime divides both new norm coordinates, it divides A²−6 = 43·73·3697·695593. Only 43 is inert, already locked and excluded by seed primitivity. Then B(h) grows quadratically and every shifted chart has the requisite hole.

```python
b,k,x,y = 3231614,117,999734,9085547
assert (2*b,4*b-5+k) == (6463228,12926568)
assert x*x+y*y == 8*b*b-3 and gcd(x,y)==1
for p in primes(3000):
    if p==2:
        continue
    L,E = 2*b*b-2,2*b*b
    Q = {j*(j+1)%p for j in range(p)}
    seen = {z%p for q in Q for z in (q,E-q,L+q,L+E-q)}
    seen.update((2*L+j*(j+1))%p for j in range(1,k+1))
    seen.add((2*L+k*(k+1)+2*k+8)%p)
    assert len(seen)<p, p
assert (3000-16*(4+k+1))**2 > 17**2*3000
A,C,v=4*b-x-y,4*b+x+y,x-y
P=[43,73,3697,695593]
assert A*C-v*v==6 and A*A-6==P[0]*P[1]*P[2]*P[3]
assert all(all(p%d for d in range(2,isqrt(p)+1)) for p in P)
assert [p for p in P if p%4==3]==[43]
```

## Quantitative refinements and short intervals

Use D=T/(log T)^8 and choose z via s=log D/log z=2+A(log T)^(-α), with fixed 0<α≤1/3 and sufficiently large fixed A. The [quantitative lower linear sieve as stated by Wu, Lemma 3.1](https://www.cambridge.org/core/services/aop-cambridge-core/content/view/72EAECCAFD5999EB571250462322EF91/S144678871800023Xa.pdf#page=5) gives an O((log D)^(-1/3)) main-factor error. Since f(s)=(2e^γ/s) log(s−1) for 2<s≤3, the positive main term is ≫T/(log T)^(1+α), whereas the aggregate CRT remainder is O(T/(log T)^5). Thus the bonus is ≫√T exp(−C(log T)^(1−α)), with k=(1/2−o(1))z. In a cap interval of length H√X near X, take T comparable to H. This is [Gauss’s moving threshold](https://github.com/eliottcassidy2000/math/blob/52021f6cadaeea6bde6a3e07bcba2be2122a909a/research/gilbreath_fifth_ramp_near_linear_sieve_threshold_20261214.md) with the larger half-cutoff and the prescribed downward hot jump. In particular α=1/3 gives B^(1/4) exp(−C(log B)^(2/3)) on dyadic intervals, on ≫√X/(log X)^(4/3) admissible caps.

Alternatively, [the thin CRT progression](https://github.com/eliottcassidy2000/math/blob/3df01d39a619f51409d95514061efa09b1c94f47/research/gilbreath_fifth_ramp_thin_root_discriminant_log_bonus_20261214.md) locks only the 3/8 of prime classes where the inert collision polynomial can have a root. Their product through z, together with the fixed small wheel, gives log B=(3/4+o(1))z and a bonus of (2/3−o(1)) log B in the downward-jump variant. [Ramanujan independently obtained the fixed-exponent dimension-one consequence](https://github.com/eliottcassidy2000/math/blob/e1e4dc1a042d3834efc3a34015e6c16c6f03760f/research/ramanujan_gilbreath_fifth_ramp_dimension_one_quarter_power.md).
