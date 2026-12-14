# A quarter-power fifth tail from the inert-prime linear sieve

**Theorem.** For every fixed (0<epsilon<1/4), every sufficiently large ([X/2,X]) contains (gg_epsilon sqrt X/log X) even full-gap caps (B) with an admissible word of
[
  2B+Omega_epsilon(B^{1/4-epsilon})
]
successive cold comparisons (full gap differences exactly 2), then a first hot **downward** jump of 8 (half-difference 4). This is wheel admissibility, not occurrence on consecutive primes. The improvement over the previous [unspecified power](https://github.com/eliottcassidy2000/abstract-structures/blob/2fa4809f888a2bff5fafa9d37de32e87f37fdf30/cards/marked-ray-escape/gilbreath-polynomial-fifth-tail-by-collision-sieve.md) is to sieve only the incompatible, inert-prime collisions, obtaining dimension exactly one. An independent improvement is that a sieve cutoff (z) pays for a fifth tail of length ((1/2-o(1))z), rather than treating every appended address as a new hole.

## The discrete chart

Use [Gauss's parabolic norm](https://github.com/eliottcassidy2000/math/blob/6bdfe915d10ef4de0b884562244b78d9273b1428/research/gilbreath_parabolic_norm_equal_ramps_logarithmic_fifth_tail_20261214.md):
[
 b=1+t(t-1)/2,qquad
 8b^2-3=(t^2+1)^2+(t^2-2t+2)^2.
]
The two square roots in this sum have sum (4b-1), so an inert prime dividing this norm would divide both roots and hence 5; impossible. Also (4b^2+1) has no inert prime divisor. Put (L=2(b^2-1)), (E=2b^2). Take two copies of the full-gap mountain ((2,4,ldots,2b,2b-2,ldots,4)). Their prime-label offsets lie in four charts
[
  Q,quad E-Q,quad L+Q,quad L+E-Q,qquad Q=j(j+1).
]
Then append (2,4,ldots,2k), followed by (2k-8). The extra offsets lie in (2L+j(j+1)) for (1le jle k), with the final hot point (2L+k(k+1)+2k-8). There are (4b-5+k=2B+k-5) cold comparisons and (B=2b) if (4<k<b).

Completing the square on (j(j+1)) gives the signed centers
[
 -1/4,quad E+1/4,quad L-1/4,quad L+E+1/4,quad 2L-1/4 .
]
Among the first four, their opposite-center differences, up to sign and a factor (1/2), are (4b^2+1,5,8b^2-3). The *additional* opposite collision with chart five can occur only at primes dividing 5 or
[
 F(t)=4b^2-9=(t^2-t-1)(t^2-t+5).
]
At split primes even opposite charts with the same center coincide as sets, so there is no incompatible collision.

For a fixed large (K_0), take (t) a multiple of the odd primorial through (K_0). At these small primes (bequiv1), (Lequiv0), so the fifth chart is already present and the entire five-chart union is just (Qcup(2-Q)). It has at least two holes for (pge17) by the two-character estimate below. Check (p=3,5,7,11,13) with (kequiv5005pmod {15015}), which gives (kequiv1pmod3) and (kequiv0pmod{5,7,11,13}). The single hot point does not fill the wheel. At 2 all offsets are even.

## Pay for newly occupied holes, not for all labels

For (m) distinct compatible signed centers, expand the hole indicator as a product of (m) half-character factors, with at most (m) zero-center corrections. The [squarefree Weil bound](https://pmc.ncbi.nlm.nih.gov/articles/PMC1079093/) gives (p/2^m+O(sqrt p)) holes uniformly for (mle5). For (m=2) the explicit lower bound (p/4-sqrt p/4-2>1) for (pge17) suffices. Thus through (z), outside the fixed small wheel, it is enough to exclude inert factors of (F(t)). The fifth complete chart is then safe, even after adding the hot point.

For (p>z) keep only the (mle4) distinct compatible old centers and test exactly the (k) furnished fifth offsets. Write each old hole requirement as (chi(x-c_i)=sigma_i), with zeros excluded. Substituting (x=2L+j(j+1)), each center different from the fifth center gives a squarefree quadratic in (j); quadratics for distinct centers have disjoint roots over the algebraic closure. A center coinciding with the fifth contributes the character of a square. It either prevents every fifth offset from filling an old hole, or can be dropped from the requirements. Therefore the number of *new* residues among the (k) offsets is at most
[
 k/2^{m-1}+O(p^{3/4}) qquad(k<p).
]

Here is an elementary completion of the incomplete estimate using only the same pure Weil bound. For every nonempty subset of the noncoincident centers let (G) be the product of their quadratics, of degree at most 8. It is squarefree. For (0<h<p), the roots of (G) cannot form a set invariant under translation by (h): every nontrivial translation has orbits of size (p), but the set has fewer than (p) roots. Hence (G(j)G(j+h)) is not a square, and its complete character sum is (O(sqrt p)), with at most 16 zero or repeated-root corrections. Average the sum on an interval (I) over shifts (0le h<H), losing (O(H)) at its ends. Cauchy--Schwarz, extending the square norm to all (jinmathbf F_p), bounds it by
[
 O!left(H+rac{sqrt p}{H}sqrt{Hp+H^2sqrt p}ight)
 =O(p^{3/4})quad(H=lfloorsqrt pfloor).
]
Expand the substituted indicator and account for the bounded number of roots to obtain the displayed upper bound. Counting repeat residues as distinct only overcharges the new holes.

Choose (kequiv5005pmod{15015}) as large as possible with (kle z/2-z^{7/8}). For (z<ple32k), subtracting the new-residue upper bound from the old-hole lower bound leaves
[
 (p-2k)/2^m-O(p^{3/4})>1
]
for all sufficiently large (z), including every opposed collision prime. For (p>32k) the elementary bound (p/16-O(sqrt p)>k+1) suffices. A hole survives the single hot endpoint in both ranges. This is the ((1/2-o(1))z) tail claim.

## Dimension one and the exponent

Write (t=M n), where (M) is the fixed odd primorial through (K_0). For primes (p>K_0), the change (nmapsto t) is invertible. Only primes (pequiv3pmod4) are sieved. The number of excluded residue classes modulo (p), extended to all primes by zero on the split primes, is exactly
[
 ho(p)=rac{1-chi_{-4}(p)}2igl(2+chi_5(p)+chi_{-19}(p)igr).
]
Indeed 5 and (-19) are the two discriminants, and the quadratics have no common root outside the primes dividing 6. The constant term is 1, and all other terms are nonprincipal fixed Dirichlet characters. The prime number theorem for fixed progressions and partial summation give the dimension-one product condition and (V(z)asymp1/log z).

In an (n)-interval of length comparable to (T), CRT counts the bad classes for each squarefree (d) by interval length times (ho(d)/d+O(ho(d))). The aggregate error through level (D) is (O(Dlog^3 D)), since (ho(d)le4^{omega(d)}le d_4(d)). Use the [dimension-one lower Rosser--Iwaniec sieve](https://www.impan.pl/shop/publication/transaction/download/product/102606?download.pdf) with (D=T^{1-2epsilon}) and (z=T^{1/2-2epsilon}). The ratio (log D/log z>2) is fixed, so the lower sieve has a positive main term (gg_epsilon T/log T), dominating the error. The (n)-interval corresponding to (X/2le B=(Mn)^2-Mn+2le X) has (Tasympsqrt X) and distinct (n) give distinct caps. Thus (kasymp zasymp_epsilon B^{1/4-epsilon}), with at least the asserted count of caps.

The same local argument, without the lower sieve, also gives an explicit CRT-only bound (2B+(1/4-o(1))log B) along infinitely many caps: choose (z=(2+o(1))k) with (z-2kgg k^{3/4}), put (t) equal to the odd primorial through (z), and use the prime number theorem. Here (log B=(2+o(1))z).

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
