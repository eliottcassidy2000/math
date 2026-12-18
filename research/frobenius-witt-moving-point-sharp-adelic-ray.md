# A moving marked point: sharp split-Witt decay and its prime-divisor correction

The [quartet height bounds](https://github.com/eliottcassidy2000/abstract-structures/blob/c554d755e24207db032c31597363c4740ae534c0/abstract-concepts/split-witt-quartet-height-power-decay.md) and [Euler's three-leg bound](https://github.com/eliottcassidy2000/absolute-shtuka/blob/f29ab3102427093d3d4fda5e3ea8aa5cfb225b81/sources/frobenius-witt-cross-ratio-three-leg-height-bound.md) give global inequalities for the whole projective moduli space. Here is a sharp arithmetic ray, using the exact correction at a single colliding pair. Let g=3d/2, even d>=4, and delta=(g−3)/(3(g−1)). For rational configurations
```
lambda(N) = (infinity, 0, 1, ..., g−3, N),     N>g,
Q(N) = prod_(j=0)^(g−3) (N−j),
```
the normalized residual product satisfies uniformly
```
U(lambda(N)) is comparable (constants only in g) to
 Q(N)^(−delta) prod_(p|Q(N)) (1+1/p).
```
In particular its exact height exponent along this ray is −(g−2)delta (the largest cross-ratio height is comparable to N). This does not assert that this family is extremal among all rational configurations.

## 1. Exact local correction for an isolated pair

Take q>=g, integral nodes with just one pair at common depth c>=1 and all other pair valuations zero (using a projective chart if needed). Move the pair to 0,pi^c by an integral affine change. For a vector polynomial F of degree <d, let X=F(0), Y=(F(pi^c)−F(0))/pi^c. Let f be the full residue polynomial. Write s for its number of zeros at the g−2 isolated nodes and put G=1+q^−1+q^−2, M=q²G, C_0=(1+q^−1)³. Define
```
L_out = E[1_(f≠0) M^s],
L_0   = E[1_(f≠0, f(0)=0) M^s],
L_1   = E[1_(f≠0, f(0)=f'(0)=0) M^s].
```
On f with root at the pair, s<=d−2, so X,Y and its s active isolated evaluations are a simultaneous split integral frame, by Hermite Vandermonde modulo pi. Upon fixing f, all active isolated factors cost M independently, and X is uniform in pi O³. If Y has depth k, the unrestricted-X pair moment is J_2(c+k)=C_0 q^(c+k)−G/q (the same branch recurrence as in the two-node residue tree). Restricting X to pi O³ gives q³(C_0 q^(c+k)−G), since the discarded outside of pi O³ had weight one. If f'(0) is nonzero, k=0. Otherwise E q^k=q(1−q^−3)/(1−q^−2) = 1+q/(1+q^−1). If f is not a root at the pair, both pair weights are one; active isolated factors are still independent by ordinary interpolation. Therefore the exact slope is
```
kappa(c) = q^3 C_0 q^c [L_0 + q/(1+q^−1) L_1]
                 + L_out − (1+q³G)L_0.
```
These means can be evaluated by the usual expansion of M^s in selected vanishing nodes. With y=q^−1+q^−2 and r in {0,1,2},
```
q^(3r) L_(r) =
 sum_(j=0)^(d−r−1) binom(g−2,j) y^j (1−q^(−3(d−r−j))),
    L_(0)=L_out, L_(1)=L_0, L_(2)=L_1.
```
Indeed specify j isolated zeros and r confluent conditions at the pair; the residue probability before subtracting the zero polynomial is q^(−3(j+r)). Normalize by q^(3r) and sum. The indexing L_(r) just labels the uniform formula, distinct from the subscripts used above.

For large q, L_out=G^(g−2)+O_g(q^−d), q³L_0=G^(g−2)+O_g(q^(−d+1)), and q⁶L_1=G^(g−2)+O_g(q^(−d+2)). Also K_d=G^g+O_g(q^−d). The normalized ratio therefore has the uniformly valid first-order law
```
U_p = q^(−delta c) [1+q^−1+O_g(q^−2)]  (c>=1).
```
The exponent uses the pair bracket depth c and beta−1=delta. The coefficient comes from C_0/G²; the term L_out−(1+q³G)L_0 is O_g(q^−1) before multiplying by q^(−c), hence cannot change first order. This is a local density greater than its pure power by a product-type correction, even though the projected forest count is one for a single pair.

## 2. Global ray and bounded exceptional-place corrections

Outside the fixed finite set of primes <=g, N meets at most one of the fixed finite nodes modulo p, and does not meet infinity in primitive homogeneous coordinates. At each p dividing Q(N) the preceding formula applies with c=v_p(Q(N)); at all other large primes the ratio is exactly one. Dividing by (1+p^−1) leaves factors 1+O_g(p^−2), bounded above and below uniformly over every allowable subset of sufficiently large primes by convergence of the geometric comparison.

At a fixed small p, let M_p bound the valuations of all differences between distinct fixed finite anchors. The initial M_p+1 layers have bounded lengths. If N is deeper than that from an anchor, it can be deeper for only one anchor and thereafter it creates exactly one pair clade. All other clade lengths remain bounded; its extra depth differs from v_p(Q(N)) by a bounded amount. The projected forest factor ignores this long pair, since size two is not divisible by three. Therefore the sharp clade upper and lower bounds from the [forest comparison](https://github.com/eliottcassidy2000/math/blob/83e8d0d23d3a3e9aeafce7fd9994f8dafe110a14/research/frobenius-witt-graphic-forest-factor-uniform-euler-upper.md) give U_p comparable to p^(−delta v_p(Q(N))) uniformly in N, up to a constant depending only on the fixed bank and p. If there is no deep pair then all depths at that place are bounded and the same estimate is immediate. The finitely many small factors (1+1/p) can be included in the two constants. This proves the ray law.

The factor prod_(p|Q)(1+1/p) is Q^o(1), by absorbing each factor into p^epsilon beyond a fixed cutoff. Also Q is comparable to N^(g−2), and any cross-ratio either is constant or a fixed rational fractional-linear function of N. The anchored ratio N itself appears.

## A matching moving rational point formula and a lower bound on the full count

The same argument works with a moving primitive pair (a,b), b positive, instead of (N,1). For the fixed labelled bank infinity, 0, ..., g−3 define Q(a,b)=|b prod_(j=0)^(g−3)(a−jb)|. At large p it meets exactly one anchor if and only if p|Q, including the infinity anchor if p|b, and the pair depth is v_p(Q). The small-place proof is identical using homogeneous brackets, since at most one anchor can share arbitrarily many digits. Thus U is comparable to Q^(−delta) prod_(p|Q)(1+1/p), uniformly in primitive (a,b) off the anchors. Taking b between R and 2R and a between (g+1)R and (g+2)R gives order R² coprime choices; restrict to any fixed positive-area box whose ratios avoid the fixed anchors (or use the box as given for the upper bound on Q, since it still has only O_g(R) excluded exact-anchor pairs). The estimate Q=O_g(R^(g−1)) gives at least a constant times T^(−2/((g−1)delta))=T^(−6/(g−3)) labelled banks with U>=T. A fixed three-name frame makes all those ratios projectively distinct. This supplies a lower exponent 2 at g=6, in contrast to the best current upper exponent 4.

There is also a general lower estimate in any primitive homogeneous frame: with V the absolute bracket product, U ≫_(g,epsilon) V^(−delta−epsilon). For every clade size h, delta binom(h,2)−gamma(h) equals [h(h−3)/2+1_(3 does not divide h)]/3, nonnegative for h>=2. The two-sided clade estimate and forest factor >=1 then give the local lower comparison; fixed per-prime constants cost only V^epsilon since primes dividing V have positive integral depth. This improves the exponent beta in the earlier coarse homogeneous lower bound.

## Quantitative form of the Northcott consequence

Independently of the ray, Euler's stronger exponent 2delta implies for every eta>0 that the number of labelled configurations modulo PGL2(Q) with U>=T (0<T<=1) is O_(g,eta)(T^(−3(g−1)−eta)). Fix three names at infinity, zero, and one. There are O(H²) rational choices of height at most H per remaining name; take the product over the g−3 names and use H<=const T^(−1/(2delta−epsilon)) with small enough epsilon. This simple consequence is superseded by [Shannon's adaptive-anchor and reduced-triple refinement](https://github.com/eliottcassidy2000/abstract-structures/blob/00559a794d1c7db46e631b1886bd92e385b733c8/abstract-concepts/split-witt-adaptive-anchor-count-uniform-exponent.md), which gives upper exponent at most 4. The moving-point lower family above does not match it.

## Archive paths

* [Farey-window rigidity](https://github.com/eliottcassidy2000/math/commit/0c9925694058ca529c2f2158611b0ea593431724): separate the width cost from the interior shape. Here the pair depth gives the exponential cost, and the isolated residue counts give its first-order correction.
* [Geometric four-block autocorrelation](https://github.com/eliottcassidy2000/math/commit/c2039ca2735f2325e8aa54ddde3d8b5ca9bad030): retain named overlap terms before extracting a discrepancy. The two rooted residue means in the pair chart cannot be replaced by a universal pair count before taking the density ratio.
* [Mathieu/Apéry half-period residue experiments](https://github.com/eliottcassidy2000/math/commit/1ff126f6ed0a21cebb3efaec0ffe1f13325b8907): a finite group/prime-wise identity can separate universal first-order behavior from exceptional local factors. Here the (1+1/p) correction is explicitly attached only to primes meeting a named anchor.

This is a split moduli calculation. It uses exact prime *multiplicities* in Q(N); it is not a comparison with the radical or with Diophantine approximation.
