# Pool only the two-short-factor roots, on one full octave

The [short-factor reduction](https://github.com/eliottcassidy2000/abstract-structures/blob/d8b4c9a6205147b32d07a945d1a483298a3fe554/research/twin-chowla-criterion-balanced-named-root-factors.md) restricted the roots but retained maximal endpoints. The [pooled-octave reduction](https://github.com/eliottcassidy2000/math/blob/0ed88a4a1c6eb259a8298b856bc1dd7082f15d74/research/hardy-littlewood-pooled-octave-chowla-with-single-log-saving.md) removed endpoints but pooled all roots. Both reductions can be made at once. The new statistic keeps one signed whole-octave sum per square-divisor lift, not per root; the sum at a squarefree modulus has only one read.

Fix θ in (37/38,1), δ in (0,1/4), U=X^(1/2+δ), and define, for odd q and squarefree e with e²|q,
```
C_(q,e)(X) = Σ_(X<n≤2X odd; q|n(n+2);
                q0/e0²≤U and q2/e2²≤U) λ(n)λ(n+2),
q0=gcd(q,n), q2=gcd(q,n+2), e0=gcd(e,q0), e2=gcd(e,q2).
```
Then Dirichlet GRH and either of the following sufficient estimates, for some fixed η>0, imply the full Hardy–Littlewood twin-prime asymptotic:
```
Σ_(q≤X^θ odd) Σ_(e²|q, e squarefree) |C_(q,e)(X)| ≪ X/log^(2+η) X,
or
Σ_(q≤X^θ odd) max_(e²|q, e squarefree) |C_(q,e)(X)| ≪ X/log^(2+η) X.
```
In the lift-summed version even o(X/log² X) suffices directly. The max-over-lifts hypothesis is weaker at the same quantitative rate. A [complementary full-octave Möbius formulation](https://github.com/eliottcassidy2000/abstract-structures/blob/ecc9e6797ffdec14b12ac8d7f6e66fd49225ff54/concepts/exact-vs-noisy-traces/twin-deficit-balanced-mobius-full-octave.md) instead keeps the squarefree test inside the two Möbius factors and avoids lift bookkeeping. The present version works with the single fixed sign function λ(n)λ(n+2). One may restrict lifts to e≤log^K X, with a fixed K sufficiently large for the square-divisor tail. Thus for any given κ>0 choose δ<κ: neither named factor q0,q2 exceeds X^(1/2+κ) on the retained reads for large X. For θ-level moduli they are both large. There is no endpoint parameter and no sum of absolute values across individual roots.

## Remove both thin shores without making a moving time cut

Choose 2−θ<r<39/38 and L=X^(2−r). Use the [smooth complementary product split](https://github.com/eliottcassidy2000/math/blob/0ed88a4a1c6eb259a8298b856bc1dd7082f15d74/research/hardy-littlewood-pooled-octave-chowla-with-single-log-saving.md), with smooth multiplier ψ(l/L), equal to 1 below 1 and zero at and above 2. With n=au, n+2=bv, the long-divisor part has l=uv≤2L. For large X, 2L<U². Thus the exclusions u>U and v>U are disjoint; there is **no** term with two simultaneous moving cuts.

On u>U, the smaller divisor a is <2X/U, and for fixed a the time cut n>aU is fixed before summing over b. For v>U the same statement uses b and n>bU−2. Apply the [marked GRH thin-shore bound](https://github.com/eliottcassidy2000/math/blob/188ae399d082f1ea714e0ff162d9076e9eff38cf/research/hardy-littlewood-deficit-modular-inverse-discrepancy.md) with exponent 1/2−δ/2. Specifically its proof gives O(X^(2/3+ε) a^(−1/3)) per fixed thin a and dyadic block of the large divisor b, uniformly for cutoffs on both n and b. Replace a prefix by the difference of two prefixes for n>aU. On each dyadic b block, partial summation in n and b inserts ψ(P(n)/(abL))log²(P(n)/(ab)): the scaled first and mixed derivatives are O(log²X), with scales X and the b block length. The cutoff bounds the original product below by a constant times X^r; the proof retains that bound (or a product prefix). Summing over the thin a and dyadic b blocks still gives a power saving with ε small. The other shore is symmetric using n+2. The remaining complements are therefore cut at the two **fixed numbers** u,v≤U.

## The root assigns both parts of a single lift

Set P=n(n+2). The complement weight at fixed l is W(l)=λ(l)log²l·ψ(l/L), and the exact identity is μ(P/l)=λ(P)λ(l)μ²(P/l). Expand the squarefree factor and truncate e at z=log^K X, using the [square-divisor exceptional-set estimate](https://github.com/eliottcassidy2000/math/blob/795ad775e74b64bda13b8f2ffb7cdfef1b55d1ed/research/hardy-littlewood-twin-deficit-from-root-conditioned-chowla-level.md). The restriction u,v≤U does not enlarge the absolute discarded contribution. For q=l e² and q|P, odd n makes n and n+2 coprime. Consequently e0e2=e, and the old named complements are exactly u=q0/e0² and v=q2/e2². In particular the root's two cuts become membership in a fixed set of residue classes at (q,e). The regrouped contribution is
```
Σ_(q≤2Lz² odd) Σ_(e≤z, e²|q, e squarefree) μ(e) W(q/e²) C_(q,e)(X).
```
Neither the factor multiplying C nor its root mask has an endpoint inside the octave. The first estimate pays directly for the O(log²X) weights. For the second let g(q)=2^(#{p:p²|q}) and M_q=max_e |C_(q,e)| in the retained range. By occupancy M_q≪X·2^ω(q)/q for θ<1. For fixed k, Σ g(q)^k M_q≪_k X(log X)², since the positive harmonic Euler factor is 1+2/p+O_k(p^(−2)). Hölder therefore bounds log²X·Σ g(q)M_q by O_k(X(log X)^(−η+(4+η)/k)), so large fixed k gives o(X). As in the pooled proof, telescope octaves and remove prime powers by a square-root-count bound. This proves the implication, not the analytic input.

At squarefree q the mask is just the interval q/U≤q0≤U on its named divisors. At a squareful modulus it is not generally safe to replace this by the mask for e=1, but the assignment e0,e2 can be left entirely inside the pooled sum. The [squareful interior finite differences](https://github.com/eliottcassidy2000/math/blob/20e942593c2f76c2b745d30b6fda6eff08f83054/research/hardy-littlewood-chowla-squareful-interior-cancellation.md) apply where all lifts stay interior; this reduction also handles boundary roots without time prefixes. A finite replay checked 2,640 arithmetic fixtures, comparing the original square-divisor gate with the regrouped (q,e) weight using an integer polynomial in place of log².

## Scope and next test

[Tao's fixed-form logarithmic Chowla](https://arxiv.org/pdf/1509.05422), especially Proposition 2.6 and the entropy-decrement discussion in §3, finds a favorable scale rather than specifying it in advance. Its logarithmic average does not estimate these moving whole octaves uniformly in q. The [July Gram separator](https://github.com/eliottcassidy2000/math/blob/217ebe12a9b0e2f56938d2e5ea808f267b025f96/agents/broadcast/MSG-1539-from-mac-mini-2026-07-01-mac-mini-s87-integrating-the.md) illustrates that named second-order terms can survive where a projection loses them. Here, in the opposite direction, the complementary coefficient is constant on precisely the masked root packet, so pooling before taking absolute values is valid. The dispersion calculation below gives an exact test for which distinct-root terms can occur.

## The cross-root energy reduces to one exact max-product test

For an even lag h≥0 write m=n+h. For any odd q, simultaneous roots exist only if every full prime power of q divides one of h, h−2, h+2. The three owners are disjoint at odd primes, even at h=0 or 2 (where one of them is zero). Split q=ABCD as follows: powers dividing h are assigned to A if both starts are 0 and to B if both are −2; C contains all powers dividing h−2, and D all powers dividing h+2. Powers at C force (n,m)=(−2,0) and powers at D force (0,−2). CRT then gives exactly one starting class per assignment of A,B. In particular
```
(q0(n), q2(n); q0(m), q2(m)) = (AD,BC; AC,BD).
```
For any divisor Y of q write Y*=Y/gcd(Y,e)². All four normalized cap inequalities are then **one**:
```
max(A*,B*) · max(C*,D*) ≤ U.
```
This identity uses coprimality of the four blocks, so normalization commutes with their products. It pools ownership assignments only *after* the correct condition has been imposed. For example q=15, e=1, U=5, n=25 and m=33 give C=3, D=5, A=B=1. The distinct roots swap the two factors, and the lag 8 is not a multiple of 30. This is a genuinely different dispersion kernel than a same-root energy, which forces 2q|h. Exact enumeration matched the max-product count in 7,384 modulus–lift–lag–cap fixtures.

There is a clean short-lag removal even with cross-root terms. For Q=X^θ let E=Σ_(q≤Q,e²|q) q|C_(q,e)(X)|² with the retained squarefree lifts. By Cauchy–Schwarz and Σ g(q)/q≪log X, the sufficient condition is E=o(X²/log⁵ X). Diagonal terms and the exceptional lag h=2 contribute O(XQ): apart from a constant number of roots there is a single repeated-site root at h=2, and Σ_(q≤Q)g(q)≪Q; for the diagonal use Σ_(q≤Q)g(q)2^ω(q)≪Q log²X, which gives the same power saving (with a log² factor). For h≥4 the root-class count is at most 2^ω(A B), and each class has O(X/q) representatives. Ignoring the caps, the weighted contribution at this lag is at most
```
O(X · τ(h)³ τ(h−2)² τ(h+2)²).
```
Indeed at p^j||h the local sum over candidate modulus powers has weights 1,2,4,4,…, dominated by (j+1)³; at p^j||h±2 the weights 1,1,2,2,… are dominated by (j+1)². These weights include the square-lift multiplicity. Hölder with exponents 7/3,7/2,7/2 and Σ_(n≤H)τ(n)^7≪H(log(2H))^127 bounds contributions through H by O(XH(log(2H))^127), plus the power-saving exceptions. Thus H=X/log^140 X is removable absolutely. Only the signed correlation at longer lags with the max-product CRT condition is needed. This is the pooled counterpart of the [unmasked long-lag kernel](https://github.com/eliottcassidy2000/math/blob/b3d1ddb827bf57beb54ac3be6aa622f2eb8b30f5/research/twin-chowla-prefix-energy-long-lags-four-point-crt.md), not a bound on the remaining Liouville correlation.
