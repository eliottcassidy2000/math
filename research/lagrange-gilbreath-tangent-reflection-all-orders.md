# Reflection removes every odd order from the tangent tail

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

## Quadratic test with a displaced switch

For q(z)=α((z−s)/s)² the switch has u=w+1/2=√k/(√k+√(k+1)), not 1/2. Integrating the two quadratics exactly gives
```
∫_0^1 H(s(k+u)) du = α/[3(√k+√(k+1))²]
                    = (α/12n)[1+1/(16n²)+1/(128n⁴)+O(n⁻⁶)].
```
This also checks the fourth-order ledger's mass coefficient B=1/192 at η=θ=0. Neither this example nor the general involution controls actual consecutive-prime gaps or proves Gilbreath.
