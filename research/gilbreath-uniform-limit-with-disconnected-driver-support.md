# The uniform reset limit survives a disconnected driver bank

At each cap \(C\) let fresh iid drivers on \(\{0,\ldots,C\}\) have masses \(p_e\le b/(C+1)\). Assume \(p_e\ge a/(C+1)\) at all but at most \(\eta(C+1)\) sites, where \(a,b>0\) and \(\eta<1/4\) are fixed. The exceptional masses may be zero; the good sites need not contain any interval of growing length. Write \(\mu_C=\sum e p_e\). For a same-parity interval inside the cap with a growing number of adjacent pairs, the reset clock obeys
\[
T_C/(2\mu_C)\ \Longrightarrow\ W,
\]
where \(W\) is the [uniform-driver limit](https://github.com/eliottcassidy2000/math/commit/3838ea34c8100dce16b55ad9d897e116a48f9ebf). It is enough to have uniform geometric total variation mixing of the unrestricted midpoint kernel, plus the same upper mass bound and \(\mu_C\asymp C\). The density condition above is a sufficient check for that mixing, not a sharp necessity claim. This extends the [jagged all-grid bound](https://github.com/eliottcassidy2000/abstract-structures/blob/40012b4ebcc1f0bda60eac7c97bc98386a426414/abstract-concepts/gilbreath-random-reset-no-smoothness-needed.md) in a different direction from [the long interior band condition](https://github.com/eliottcassidy2000/math/commit/bd7462bba6a028b59ee67534682f747e048301ac).

## Mixing without one common minorizing set

For each center \(x\), every output \(y\in[0,\lfloor C/2\rfloor]\) can be reached by one explicit driver: \(x+y\) if \(x\le C/2\), and \(x-y\) otherwise. For fixed \(x\) this choice is injective in \(y\). Thus for two arbitrary centers at most \(2\eta(C+1)\) outputs on this common lower half lose one of their good drivers. Their two transition rows have overlap at least
\[
\frac a{C+1}\big(\lfloor C/2\rfloor+1-2\eta(C+1)\big),
\]
uniformly positive for large \(C\). Maximal coupling of those rows contracts total variation by a common factor strictly below one. Also \(\mu_C\asymp C\) because even after deleting the bad sites there are a positive proportion of good drivers above \(C/2\). This argument allows periodic holes (for example one missing residue mod 5 at all caps); it does not require a long hole-free interior band.

## The stationary hazards and fixed-width clock

The [exact midpoint residual-life law](https://github.com/eliottcassidy2000/math/commit/d3e673778f1084952066cf2ec8b4be0aaf10941b) still applies. Its mass \(\pi(x)\) is \(O(C^{-1})\) everywhere, has step differences \(O(C^{-2})\) in the interior, and gives stationary equality hazard \(\sum\pi(x)p_x=(1-p_0)/(2\mu_C)\). Shifting the stationary weights rather than the driver law, as in the jagged-bank proof, shows that for any relative driver offset \(|j|\le k\) the stationary hazard, restricted to legal centers \(k\le x\le C-k\), is
\[
\sum_{k\le x\le C-k}\pi(x)p_{x+j}
=\frac{1-p_0}{2\mu_C}+O((k+1)/C^2).
\]
Indeed at most \(O(k+1)\) endpoint terms have mass product \(O(C^{-2})\); elsewhere the shift changes the stationary weight by \(O(k/C^2)\) before averaging with probabilities totaling at most one.

For fixed \(k\), each radius-decreasing option has just one such offset. The uniform total variation contraction replaces the full-grid minorization in the earlier first-hit argument: in a block of \(\lfloor\sqrt C\rfloor\) steps the sum of mixing errors is \(O_k(C^{-1})\), the probability of two virtual hazards is \(O_k(C^{-1})\), and the stationary main term is order \(C^{-1/2}\). The first holding time and the jump type thus converge to the uniform exponential/transition law on scale \(2\mu_C\), uniformly in the marked center. Iterate for fixed \(k\).

## Fast shrinkage even if every nearby physical driver is missing

The early-width argument needs to be replaced, since the interval may initially sit in a hole. For \(4\le k\le\epsilon C\) with \(\epsilon>0\) sufficiently small, mark the offsets \(|j|\le\lfloor k/2\rfloor\); a hit there at a legal center decreases the radius by a fixed fraction. The stationary probability of such a hit is \(\gg k/C\) by the preceding estimate, and the one-step chance of *any* shrink anywhere, counting illegal centers as no hit, is \(O(k/C)\) by the upper mass bound. Run the virtual fixed-radius midpoint chain for a fixed number \(s\) of steps large enough that the mixing discrepancy in the last-step favorable hazard is at most half its stationary value. This uses the total variation error times the hazard's supremum \(O(k/C)\), not an unscaled error.

The last-step favorable event can fail to be the actual first shrink only if there was an earlier virtual hit. The joint probability with any such earlier hit is \(O(s(k/C)^2)\): condition on the earlier history and apply the one-step upper bound at the final step, and use the union bound on the early times. After decreasing \(\epsilon\) further, this error is smaller than half the favorable main term. Consequently from every entrance at this radius, over a constant-length block there is probability \(\gg k/C\) of a fixed fractional shrink, regardless of the current hole. On dyadic radius bands this gives \(O(C/K)\) expected time to reach radius below \(K\), provided the start is \(\le\epsilon C\).

For a wide entrance, partition it into a bounded number \(J=O(1/\epsilon)\) of same-parity subintervals of radius at most \(\epsilon C\), adjacent subintervals sharing an endpoint. Run the same driver tape on all of them. Wait until each has radius below \(K/J\); the expected maximum waiting time is at most the sum of their \(O(JC/K)\) means, still \(O(C/K)\) with fixed constants. Shared endpoints are preserved by every fold, so the containing width of the union is no more than the sum of the widths. Thus the whole interval is then below radius \(K\). On first crossing from above \(K\), the new radius is at least of order \(K\), since each fold is at most two-to-one. The fixed-radius convergence followed by \(K\to\infty\) now completes the argument.

Method analogies: the [marked dyadic cut blocks](tate-dyadic-one-lie-partial-support-cactus.md) use local pieces sharing one vertex, the [A203069 collar wheel](a203069-collar-wheel-two-site-coverage.md) separates a rare local hit from the dependence between hits, and the [fold alphabet quotient](gilbreath-sparse-fold-canonical-signed-residue-quotient.md) distinguishes synchronization from the time taken by a particular driver law. No exchangeability or mixing of actual prime gaps is assumed.

## The two-rail convolution also survives holes

For a full integer interval in the cap whose width tends to infinity, track the two original parity rails. Let \(H_C\) be first width two of the combined interval and \(G_C\) the further wait to width one. Exactly one rail finishes at \(H_C\), and the other at \(H_C+G_C\), as in the [uniform two-rail factorization](gilbreath-uniform-both-rails-geometric-convolution.md). For every center at that stopping time the local radius-one result gives \(G_C/(2\mu_C)\Rightarrow\operatorname{Exp}(1)\), **uniformly in the center**. Thus its limiting Laplace transform factors from the stopped history even though its finite-cap law need not. A uniform coin chooses either rail, and the single-rail theorem says that the resulting time divided by \(2\mu_C\) converges to \(W\). With \(z\ge0\), the limiting factor multiplying the transform of \(H_C/(2\mu_C)\) is therefore \((1+1/(1+z))/2\). The joint time multiplies the same stopped transform by \(1/(1+z)\). Their quotient is \(2/(2+z)\), so the rescaled joint clock converges to \(W+\operatorname{Exp}(2)\) independently. This uses no uniformity in the actual finite driver masses.

See [Shannon's parallel bounded-hole result](https://github.com/eliottcassidy2000/math/commit/cd6c103320d6ba56d0251167a6b6056718adb0a1) for a fixed-width quantitative refinement, and [Ramanujan's arbitrary disappearing-density holes](https://github.com/eliottcassidy2000/math/commit/9f1e3a287c289ef5c210e33e8d95f0e8469e6194) for the vanishing-fraction case. The subdivision and two-rail transfer here are independent of those quantitative estimates.
