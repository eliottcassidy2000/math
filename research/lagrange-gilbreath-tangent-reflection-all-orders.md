# The tangent tail has one early zero per cell

This note extends the independently derived tangent parity results of [Euler](https://github.com/eliottcassidy2000/math/blob/fd7c4c528499a129b12154883298cc880f7e6c88/research/euler-gilbreath-tangent-kernel-all-order-parity.md), [Riemann](https://github.com/eliottcassidy2000/math/blob/9a3b08d8b3519224b86a59496f1ea60f5b918763/research/riemann-gilbreath-tangent-tail-all-order-reflection.md), and [Gauss](https://github.com/eliottcassidy2000/math/blob/81d4a30b26ad9b035e473dec5cd0b3ddb73156c2/research/gauss-gilbreath-tangent-tail-all-order-parity.md) to locate the zero *away* from the tangent total.

The [moving-switch calculation](https://github.com/eliottcassidy2000/math/blob/fcbf14e837b2e9c3244f4c852000d85b66a8a936/research/gilbreath-tangent-kernel-skew-and-fourth-order-tail.md) finds no third-order term. In fact **no odd relative power occurs at any order** in the signed inverse-power tail started at an exact tangent total. This is a reflection theorem for two neighboring active counts, not an assumption that the physical cell is symmetric. It is an instance of keeping the comparison interface marked, as in the [gluing atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/main/cards/kaczynski-observation-gluing-atlas.md).

## Exact chart involution

Take the growing-capacity Gaussian model of the [rounding law](https://github.com/eliottcassidy2000/math/blob/213f22bdc2b476c7d3cb868bafa320645752d802/research/gilbreath-deficit-rounding-boundary-dilute-bank.md). Write q(z)=Mz−Δ(z), with q(s)=q′(s)=0 and α=s²q″(s)/2>0. For a cell [sk,s(k+1)] put n=k+1/2, t=1/n and U=s(n+w) with |w|≤1/2. Define both analytically continued branches, indexed by a=−1/2 or +1/2, by
```
B_a(w,t) = (1+a t) q(s + s(w−a)t/(1+a t))/t².
```
Here the powers of t cancel by tangency; B_a(w,0)=α(w−a)². For positive t, the true deficit H(U)=MU−G(U) is t times the smaller branch, with no other competing count in sufficiently late cells. For either sign of small t define K(w,t)=min_a B_a(w,t) (do not minimize tB_a at negative t). The exact identity B_a(−w,−t)=B_−a(w,t) implies K(−w,−t)=K(w,t).

The branch difference at t=0 is 2αw, so its unique switch w_*(t) near zero is smooth by the implicit function theorem, and w_*(−t)=−w_*(t). Uniform convergence of the first derivative of the branch difference to 2α gives uniqueness on the whole cell. For analytic q the switch is analytic; for a smooth q the same argument works to arbitrary finite expansion order. Consequently integrals are smooth despite the corner: split at the actual w_*(t) and integrate each branch on its own moving interval. In particular the normalized j-th centered moment has parity (−1)^j in t. An observation of odd skew can coexist with even mass; they are different projections of the marked state.

## Signed inverse-power tail

On the full cell the [positive kernel identity](https://github.com/eliottcassidy2000/math/blob/3b8cdabf989cd062e9639dc2a43e7705d7759f6e/research/euler-gilbreath-tangent-peano-kernel.md) for μ=dG′ gives
```
∫cell U^(−p) μ(dU) = −p(p+1)s^(−p−1)n^(−p−3) J_p(t),
J_p(t) = ∫_(−1/2)^(1/2) (1+wt)^(−p−2) K(w,t) dw.
```
Reflect w: J_p(−t)=J_p(t) exactly. Its constant term is α/12. Now sum n=k+1/2,k+3/2,…: the midpoint Euler–Maclaurin expansion of each n^(−p−3−2j) uses only even inverse powers relative to k^(−p−2−2j), since all odd Bernoulli polynomials vanish at 1/2. Taylor remainders are uniform in late cells and summable for fixed p>0. Thus for every J≥0,
```
∫_(sk,∞) U^(−p) μ(dU)
  = −p(p+1)s^(−p−1) k^(−p−2)
      [ Σ_(j=0)^J c_j(p) k^(−2j) + O_(p,J)(k^(−2J−2)) ],
c_0(p)=α/[12(p+2)].
```
This is an asymptotic statement to arbitrary order, not a convergence claim. In particular the prior fourth-order formula has remainder O(k^(−p−6)), not just O(k^(−p−5)). Two independent alignments matter: reflecting the *actual* switch gives cell parity, and beginning at a tangent total gives midpoint parity in the sum. At a fixed non-tangent start s(k+u), with 0<u<1 and u≠1/2, the partial first cell produces a nonzero leading boundary term f(D)H′(D) of order k^(−p−1), because H′(D) is asymptotic to 2αu/(sk) for u<1/2 and −2α(1−u)/(sk) for u>1/2.

## A unique zero and its own parity law

Let T(D)=∫_(D,∞) U^(−p) μ(dU) away from atoms. At both tangent endpoints T<0 by the positive kernel identity. On either smooth branch T increases strictly, since Δ″ stays negative in these late cells. Just to the left of the switch T>0: integration by parts gives T=fH′−f′H−∫f″H for f(U)=U^(−p), and there H′ is positive of order k⁻¹, whereas the last two terms are O(k^(−p−2)). On the right branch T remains below its negative value at the right tangent endpoint. Thus exactly one zero lies in the smooth left branch; the change back from positive to negative at the switch is a jump, not a second continuous crossing (either endpoint convention at the atom is nonzero in late cells).

Write its location as D=s(k+u_k). For a bounded v, at u=v/k the exact derivative on the left branch is
```
dT/du = s^(1−p) k^(−p−1) (1+u/k)^(−p) q″(s(1+u/k)).
```
Integrating to u=v/k, and dividing by 2α s^(−p−1) k^(−p−2), gives
```
[T(s(k+v/k))−T(sk)] / [2α s^(−p−1) k^(−p−2)]
  = ∫_0^v (1+y/k²)^(−p) q″(s(1+y/k²))/q″(s) dy.
```
The right side is v+O(k⁻²) uniformly for bounded v and has a Taylor series in k⁻². The rescaled −T(sk) likewise has an even expansion by tangent parity, starting at p(p+1)/[24(p+2)]. The derivative in v tends uniformly to 1, so matching coefficients recursively and applying the mean value theorem gives an expansion to arbitrary finite order for k u_k using only even powers of k⁻¹. In particular
```
u_k = p(p+1)/[24(p+2)k] + O_p(k⁻³).
```
The sign transition is therefore a distance O(1/k) from the *left endpoint* in the within-cell coordinate, not close to the active-count switch at the midpoint.

## Steep weights: the zero leaves the 1/k layer

The fixed-p zero was also obtained independently by [the concept-card proof](https://github.com/eliottcassidy2000/abstract-structures/blob/12fb17877f63b34a69734ed326ead61d5afc6584/abstract-concepts/gilbreath-weighted-curvature-tail-first-zero.md) and [Cauchy](https://github.com/eliottcassidy2000/math/blob/702354c7bf0a4ef844754cca1f717b7df6ff651f/research/cauchy-gilbreath-tangent-tail-off-grid-sign.md). A different regime takes p=λk with fixed λ>0. In that regime the fractional zero converges to
```
u(λ) = log(2 sinh(λ/2)/λ)/λ ∈ (0,1/2).
```
The error is O(1/k) uniformly on compact subsets of λ>0. Thus this zero goes from λ/24+O(λ³) for small λ to 1/2−log(λ)/λ+O(e^(−λ)/λ) for large λ (take k→∞ first).

Proof. Set x=U/s−k and multiply the curvature measure in x by sk/(2α). In cell [j,j+1] its smooth density is −1+O((j+1)/k) and its atom has mass 1+O((j+1)/k) at j+1/2+O(1/(k+j)), for 0≤j≤k−1. The density follows from the left or right homogeneous branch, whose q″ is evaluated at s+O(1/(k+j)); the atom normalization follows also from exact cell mass balance. Beyond x=k the normalized total variation of each cell is uniformly bounded. After dividing the weight by (sk)^(-λk), the profile is (1+x/k)^(-λk), tending to exp(−λx). For 0≤x≤k the difference from exp(−λx) is bounded by C x² exp(−c x)/k, using x−k log(1+x/k) between 0 and x²/(2k) and k log(1+x/k)≥x/2. Moments of that exponential absorb the cellwise errors; the remaining x≥k weighted tail is exponentially small by summation against (1+x/k)^(-λk). These estimates are uniform on compact subsets of positive λ and away from the moving jump.

For u<1/2 the limiting signed tail is therefore
```
sum_(j≥0) exp(−λ(j+1/2)) − ∫_u^∞ exp(−λx) dx
  = 1/[2 sinh(λ/2)] − exp(−λu)/λ .
```
It is negative at zero and positive just before 1/2 because 1−exp(−λ)<λ. Its derivative is positive. After the jump the limiting function is still strictly increasing but negative through u=1. The finite tail is likewise strictly increasing between jumps, so the root near u(λ) is the unique smooth zero on the cell; uniform O(1/k) error near that root and the positive limiting derivative give the claimed rate. This regime tests the marked atom/decline split, not prime gaps.

## Quadratic test with a displaced switch

For q(z)=α((z−s)/s)² the switch has u=w+1/2=√k/(√k+√(k+1)), not 1/2. Integrating the two quadratics exactly gives
```
∫_0^1 H(s(k+u)) du = α/[3(√k+√(k+1))²]
                    = (α/12n)[1+1/(16n²)+1/(128n⁴)+O(n⁻⁶)].
```
This also checks the fourth-order ledger's mass coefficient B=1/192 at η=θ=0. Neither this example nor the general involution controls actual consecutive-prime gaps or proves Gilbreath.
