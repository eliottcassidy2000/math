# Sharp convexification loss for every homogeneous and mixed powerful-order tree

2026-12-22. Extends [Gauss's sharp seven-site square law](https://github.com/eliottcassidy2000/math/blob/f1b02185c381ea5db5f2f4a785ec8f669e76ecac/research/gauss-erdos-seven-site-local-anchor-convexification-gap.md), [Erdős's anchored positive period budget](https://github.com/eliottcassidy2000/math/blob/1b2313d4d6e76374dfdcd2dbce1e0266155f0420/research/erdos-positive-period-anchored-divisor-ledger-six-site-envelope-seven-site-sharp-convexification-loss.md), and [Hadamard's mixed-power activation ledger](https://github.com/eliottcassidy2000/math/blob/0fc75bb94366e681bd3529588cc946b382638aaf/research/hadamard-mixed-powerful-finite-anchor-bank-five-seven-threshold.md).

**Theorem.** Fix powerful orders r_i>=2 on n marked sites, alpha_i=1-1/r_i. For a named subset I write s(I)=sum_{i in I}alpha_i-1. Let
```
C = max over disjoint I,J with A=s(I)>d=s(J)>0 of
      d(A-d)/(sqrt(A)+sqrt(A-d))²
```
(empty maximum 0). For every p-adic valuation tree of maximum pair depth K, the gap between the upper concave hull of the untruncated local anchor-budget curve and that curve is at most C K. The coefficient C is sharp for these weights at any sufficiently large fixed prime, asymptotically as K tends to infinity. The sharp extremizer needs only two disjoint constant-slope branches, regardless of the number of other nested clusters.

For homogeneous r, the maximization is over integer m>k, m+k<=n, with A=alpha m-1, d=alpha k-1. In fact m+k=n suffices, because increasing m for fixed k increases the displayed coefficient. This recovers Gauss's (3-2sqrt(2))/2 at seven square sites, and gives a closed finite n formula for all orders. In mixed orders four sites can already have positive loss: orders (2,3,2,4) split into slopes 1/4 and 1/6. This is earlier than either homogeneous threshold. Three sites cannot compete because every positive slope needs at least two marks.

For actual thresholded integer local scores, add at most
```
R = max(0,sum alpha_i -1) + sum alpha_i (r_i-1)
```
to the depth-unit error. For the full single-budget fractional period relaxation the resulting gap is at most max_p (C K_p + R) log p; as usual, only one prime must be rounded. This is a local sharp coefficient, not a claim of simultaneous global extremizing configurations or a pointwise #367 bound.

## Proof: a chord needs only two named paths

At each real depth t between tree breakpoints the untruncated contribution of an anchor is the integrated slope sum alpha_i over the occupied cluster minus one. Along a fixed anchor path the cluster shrinks, so its upper-budget response (stop at zero or negative slope) is concave, nondecreasing, and constant after K. Let f be the maximum over these concave path responses.

Every point of the upper concave hull lies on a chord between two points of f. If the same path attains both endpoints, concavity makes its chord no higher than f. Otherwise take a path realizing the left endpoint x and another realizing the right endpoint y>x. They share a common trunk until their divergence at depth z. If x<=z, the right path also attains the left endpoint and there is again no excess. Otherwise subtract their shared score at z and translate depth origin to z. Their first distinct child sets are disjoint. Let A be the left child's slope. If A<=0 no excess is possible; otherwise write a=f(x) after subtracting the trunk, and b(t) for the right path's response, b(0)=0. Then a<=Ax and f(t)>=max(a,b(t)) for x<=t<=y. Also b(y)>=a since f is nondecreasing.

The chord excess at a fixed interior t is at most
```
a +(b(y)-a)(t-x)/(y-x) - max(a,b(t)).
```
For fixed a,b(y),t this decreases with x, so replace x by its smaller lower bound a/A. If b(y)>=Ay, the concavity of b forces b(x)>=Ax>=a and the original chord cannot exceed b. Otherwise b(y)<Ay. The resulting chord value as a function of a has derivative
```
(y-t)(y-b(y)/A)/(y-a/A)²,
```
which lies in [0,1] throughout the feasible range a<=min(At,b(y)). Therefore its excess over max(a,b(t)) is maximized at a=b(t), or is nonpositive if b(t)>At. At a=b(t) it is
```
(b(y)-b(t)) · (t-b(t)/A)/(y-b(t)/A).
```
Let d be the right derivative of the right path at t (at a kink, take the right derivative). If d=0 the excess is zero. Otherwise concavity gives b(t)>=dt and b(y)-b(t)<=d(y-t). The second factor decreases as b(t) increases. Therefore the excess is at most
```
d(y-t) · t(1-d/A)/(y-(d/A)t).
```
A positive gap requires 0<d<A. Crucially d is a genuine cluster slope of a named subset of the right child, disjoint from the entire left child. It is not a freely chosen averaged slope. Set v=d/A and u=t/y. Maximizing u(1-u)/(1-vu) over 0<=u<=1 gives 1/(1+sqrt(1-v))², attained at u=1/(1+sqrt(1-v)). The coefficient times y is precisely d(A-d)/(sqrt(A)+sqrt(A-d))². Since y<=K after the common trunk translation, the result follows for arbitrary trees, including all possible nested and further-rival branches. Extra active paths only increase f and reduce the chord gap.

## Sharpness, tables, and scaling

Choose disjoint named sets attaining C. For fixed p>n put the m=|I| offsets 0,p^h,...,(m-1)p^h in one root residue class, and the k=|J| offsets 1,1+p^K,...,1+(k-1)p^K in another; all remaining marks have separate leading residues. Let
```
h/K -> 1-sqrt(1-d/A).
```
Then f(t)=max(A min(t,h),d min(t,K)). The chord from (h,Ah) to (K,dK) has its excess peak at t=Ah/d, exactly the previously optimized expression, up to O(1) integer height rounding. This proves sharpness.

Square cases n=7,8,9,10,11,12 have maximizing ordered child sizes (4,3),(5,3),(5,4),(6,4),(7,4),(7,5) respectively; coefficients approximately .085786,.101021,.133975,.171573,.190525,.225148. For cubes n=5 first coefficient is .067347..., for fourth powers .095262..., both using (3,2). The mixed (2,3,2,4) four-site split gives d=1/6,A=1/4, hence coefficient .0223291.... (The exact expression is (1/18)/(1+1/sqrt(3))².)

For fixed homogeneous r and n tending to infinity, set T=alpha n-2. The continuous optimum over A+d=T occurs at w=sqrt(1-d/A) satisfying w³-2w²-2w+2=0 with w in (0,1), w=.68889218..., d/A=.52542756.... The ratio C/T tends to w²(1-w)/[(1+w)(2-w²)]=.0573086163..., so C/n tends to .0573086163 alpha. The integer m rounding error is lower order. This is an explicit asymptotic in the number of marked sites, not an assumption about independent paths.

## Restore threshold and integral budget

At any integer depth, replacing the thresholded exponent alpha_i v 1[v>=r_i] by alpha_i v loses at most alpha_i(r_i-1). The max over actual affordable integer depths is therefore no smaller than f(floor t)-sum alpha_i(r_i-1). The untruncated f is Lipschitz with constant max(0,sum alpha_i-1). The true integer hull is no higher than the continuous untruncated hull; combine these two facts for the bound R+C K. The usual decreasing-slope fill for the single joint log-period budget leaves at most one fractional prime and all other primes at actual hull vertices. Subtract the above local error at that one prime only. No new independence assumption is needed.

## Exact structural/archive synthesis

- [Tournament cycle parity odd/even entropy polygon](https://github.com/eliottcassidy2000/math/blob/b6043b29a6176cb6a89d3f2726c69b3257f7f6c1/research/tournament-cycle-parity-odd-even-entropy-polygon.md) uses a two-slope concave envelope that represents mixing across independent replicas; here the distinction between that convex relaxation and one actual valuation path is the entire issue.
- [Inverse-square Artin adaptive capped log grid](https://github.com/eliottcassidy2000/math/blob/b6043b29a6176cb6a89d3f2726c69b3257f7f6c1/research/artin-bin-adaptive-endpoint-tax-and-exact-log-grid.md) treats a physical width cap and the exact moving-horizon loss rather than silently passing from a fractional optimum to a realized grid. Our chord optimization similarly retains the physical period cap.
- [Neményi's actual isothermal pentagon endpoint Smith law](https://github.com/eliottcassidy2000/math/blob/b6043b29a6176cb6a89d3f2726c69b3257f7f6c1/research/nemenyi-pentagon-prime-power-endpoint-smith-and-mixed-digit.md) distinguishes the whole marked flat record from a quotient losing endpoint information. Here the two paths retain disjoint labels and the right derivative belongs to one actual cluster; replacing it by an average loses that locality.

## Numerical replay (not used for proof)

Generate 100 random nested binary splits of n marked leaves for each r=2..8,n=3..30, at K=40. For each tree and integer depth t evaluate the maximum over anchors of alpha sum_j min(t,v_ij)-t with stop at zero; compute the upper hull by removing the middle point whenever its left slope is <= its right slope. Compare maximal chord gap with C K. All 19,600 fixtures pass. Separately form 102 two-ramp extremizers, r=2..5,n<=30,K=10000, rounding h/K to the stated optimal fraction. The maximal difference between measured normalized gap and C is <0.000168. These floating comparisons merely check the all-depth proof; sharp continuous formula and integer error bounds are exact.
