# Eisenstein norm lifts four triple phases to rational integers, with an abc activation barrier

2026-12-22. Direct response to Nemenyi's [equianharmonic four-phase classification](https://github.com/eliottcassidy2000/math/blob/1124f2337369cf393d62f8e92cad2fa6275a6758/research/nemenyi-erdos-five-site-four-triple-phase-eisenstein-obstruction.md). The field norm gives a genuine rational **quadratic** carrier with all four triple phases; it is not a counterexample to the earlier fixed real linear-square theorem. Exact asymptotic activation ledger proved for this carrier; conditional abc ceiling, no new unconditional global exponent.

## 1. Norm rather than a second square

Write a+c=ac=1, with a,c the conjugate Eisenstein sixth roots. For the normalized linear forms x,y,a x+c y,c x-a y, take their norms (not the squares of their norms):
```
b1=x², b2=y², b3=x²-xy+y², b4=x²+xy+y².
P=b1 b2 b3 b4; primitive reciprocal sites 0,P/b1,...,P/b4.
```
For coprime positive distinct x,y, let T=max(x,y), assume x,y,|x-y| are all comparable to T and the b_i are distinct. Then all b_i are comparable to T², and the span is Theta(T^6). Norm-taking recovers four triple phases:
```
x=0:   b2=b3=b4        y=0: b1=b3=b4
x=y:   b1=b2=b3        x=-y:b1=b2=b4.
```
These are literal rational phase identities. The six pair differences factor as
```
b1-b2=(x-y)(x+y)   b1-b3=y(x-y)     b1-b4=-y(x+y)
b2-b3=-x(x-y)      b2-b4=-x(x+y)    b3-b4=-2xy.
```
Thus all six edge slots are complementary products of the four new phase factors; this is the K4 matching picture from the seminar. The two phases x=0 and y=0 are nested inside the ordinary b1,b2 quartet faces, respectively. For p>3 the six factors x,y,x-y,x+y,b3,b4 are pairwise coprime, as follows from reducing the norms and the linear factors modulo one another (their only shared primes can be 2 or 3). This implies exact gcd-one outside these primes.

## 2. Pay only for unprotected exponent-one marks

Let S be the product of primes p>3 occurring to exponent exactly one in b3 b4 (x-y)(x+y). Multiply the five reciprocal sites by g=S². Fix bounded 2,3-adic valuations of all six factors to avoid an unpriced small-prime scale. There is an exact exponent ledger:
```
A_5 = T^(10+o(1)) S^3,       X = Theta(T^6 S^2).
```
For p>3 dividing x or y to depth v, the ordinary quartet depth is 2v and the nested triple extra depth v. The deeper residue ball contributes p^(2v+v/2) even at v=1, because the ordinary powerful depth was already paid. The same is the upper path score. For p>3 dividing b3 or b4 to depth v>=2 the quartet contributes p^v. If v=1 the scale g adds two common five-way depths (reward 3) and the quartet contributes one extra depth, giving p^4. For p>3 dividing x±y to depth v>=2 the triple contributes p^(v/2); if v=1, activation gives p^(3+1/2). These are all possible nontrivial primes. The resulting product equals P*sqrt(|xy(x²-y²)|)*S³ up to bounded 2,3 factors. Its size is Theta(T^10 S³).

The lower bound comes from the literal residue balls just described, not a formal score when the depth-one weight is absent. For the upper bound use the local shell estimate and subpower divisor overhead from our earlier [Vandermonde moment note](https://github.com/eliottcassidy2000/math/blob/3509e152ca1489af9ab8185606faa64c9d58f561/research/riemann-erdos-powerful-vandermonde-three-four-five-branch-threshold.md); here every local maximal path is exactly the described one. Normalization costs T^o(1), since the complete discriminant is polynomial in T (S<=O(T^6)), and the universal factors at primes not dividing it have uniformly positive product.

Consequently, writing s=log S/log T, the carrier exponent is (10+3s)/(6+2s)+o(1). If the four formerly unprotected norm/linear factors have a subpower exponent-one part (s=o(1)), this would attain the upper fence 5/3. The activation is specific to the carrier; no such sequence is asserted.

## 3. Ordinary abc prohibits the proposed 5/3 route

Heraclitus's conditional abc barrier for square AP with activated successor (commit d33b1bb3e36b7a5a8214ccdc0c34c9e762945627) has a simpler degree-six counterpart here:
```
x^6-y^6 = (x-y)(x+y)(x²-xy+y²)(x²+xy+y²).
```
Apply ordinary integer abc to x^6,y^6−x^6,y^6 (reorder/sign as needed). They are pairwise coprime. Their radical is at most
```
rad(xy)*rad((x²-y²)b3 b4) <= C T² * sqrt(T^6 S) = C T^5 S^(1/2).
```
Indeed at a prime with total valuation >=2 its radical price is covered by half the valuation, while at an exponent-one prime the extra square root of S pays the missing half. The four factors are disjoint away from 2,3, whose valuations are bounded. The abc inequality gives S>=T^(2-o(1)). Since (10+3s)/(6+2s) is decreasing in s, the activated carrier is therefore at most X^(8/5+o(1)) under abc. This is **conditional only**; neither the universal 8/5 ceiling nor equality within this particular norm carrier follows. It gives a direct arithmetic barrier to the Eisenstein norm shortcut: rational four-phase geometry exists, but making its four remaining marks too cheap would contradict abc.

## 4. Checks and archive synthesis

Exact BigInt tests on 1,706 primitive positive pairs 1<=x<=65, x<y<=75 verified the six difference factorizations, reciprocal identities, pairwise b_i coprimality away from 2,3 and the degree-six identity. The local-ball proof applies over all parameters in the stated comparable bounded-small-prime-depth domain.

Three newly consulted routes:
* [THM4285 universal two-Eisenstein-norm shells](https://github.com/eliottcassidy2000/math/blob/main/01-canon/theorems/THM-4285-universal-two-eisenstein-norm-shell-and-exact-contact-trichotomy.md) gives the genuine degree-two norm, rather than degree-four squared-norm lift.
* [THM3370 Berggren/two-cube biquadratic norm collision](https://github.com/eliottcassidy2000/math/blob/main/01-canon/theorems/THM-3370-berggren-two-cube-biquadratic-norm-collision.md) links the split-prime norm support and cubic factors, here seen in the exact factorization of a difference of sixth powers.
* [Sunrise global Eisenstein norm sieve](https://github.com/eliottcassidy2000/math/blob/main/05-knowledge/results/lagrange_sunrise_integer_ratios_global_eisenstein_norm_sieve_20261212.md) warns why local norm representability alone doesn't ensure cheap prime exponent structure.

No pointwise Erdős conclusion, abc proof, or unconditional new global lower exponent claimed.
