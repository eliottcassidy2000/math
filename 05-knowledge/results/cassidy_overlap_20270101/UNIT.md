# Exactly when the unit label takes over at fixed order

**PROVED.** Keep [the cap and the two probability laws](OVERLAP.md). For every fixed even $p\ge2$, suppose the smooth unrestricted band satisfies the global estimate
$$
     \int_{\mathcal H_X}|S|^{q}d\mu\le X^{1+o(1)}
             \quad\text{at some fixed real }q>p.                    \tag{1}
$$
Then at order $p$, uniformly over the distinct groups selected,
$$
 \boxed{\quad Z=(c_p+o(1))X,\qquad
        c_p=4^p\int_{1/2}^{2}|\phi(1/M)|^p\,\frac{dM}{M},
        \qquad \Omega_{n,p}=1-o(1).\quad}                          \tag{2}
$$
The leading constant is the full contribution from the single label 1. This applies to the existing [synchronized coloring](../../../research/torus-hardy-synchronized.md#definitions-and-statements) even without the additional local tests.

* **PROVED with the earlier analytic inputs.** Orders $2,4,6,8$ satisfy (2) by the [global bound at $262/27$](../../../research/torus-hardy-synchronized.md#an-unconditional-bound-on-the-cap).
* **CONDITIONAL.** Order 10 also satisfies (2) under the [Cen–Gao–Zhang–Zhang preprint estimate](#the-tenth-order-implication).
* **CONDITIONAL on Hardy.** Every fixed even order satisfies (2) by [the unrestricted band criterion](../../../research/torus-hardy-positive.md#why-the-cap-tests-hardy).

## Keeping the disappearing small bands

The [Euler comparison](../../../research/torus-hardy-synchronized.md#a-single-growing-order-is-enough) costs $X^{o(1)}$ in norm at any order at least two, so (1) holds for $f$ as well. On $M\ge X^\eta$, for arbitrarily small fixed $\eta>0$, spacing gives
$$
             \int_{M\ge X^\eta}|f|^2d\mu\ll X^{1-\eta/2+o(1)}.
$$
Indeed at fixed $M$ the radius interval has length at most $T=X/\sqrt M\ge M$ and the frequencies have spacing $\gg M^{-1/2}$. Integrating against a smooth nonnegative majorant of this length with compact Fourier support leaves boundedly many partners per label. The sum of squared coefficients is $M^{-1/2+o(1)}$. Integration over $M$ proves the estimate. Interpolation with (1) gives an $o(X)$ integral of $|f|^p$ on this range, with power saving $(\eta/2)(q-p)/(q-2)$ up to subpowers.

One cannot just leave the Euler loss $X^{o(1)}$ on the rest of the bands. For $2<M<X^\eta$ the sum vanishes unless $M\ge b^4/2$. Take $\eta$ small enough in terms of $p$. At each such $M$ use the same radius majorant with Fourier support in $[-O(1/T),O(1/T)]$ for the $p$th moment. Only **exact** frequency relations contribute. Indeed a nonzero sum of $p$ signed roots of integers at most $2M$ has modulus at least
$$
                         (p\sqrt{2M})^{-(2^p-1)}.
$$
It is an algebraic integer in a field of degree at most $2^p$, and each other conjugate has size at most $p\sqrt{2M}$. For instance $\eta=2^{-p-1}$ suffices. Distinct squarefree roots are rationally linearly independent. To see this, adjoin the roots of all constituent primes one at a time. Inductively their squarefree products are a basis with independent sign changes. A square root of a new prime already in this field would be an eigenvector of every sign change, hence a rational multiple of one basis element, impossible by prime valuations. Thus every new adjunction doubles the degree and the induction follows.

An exact relation therefore pairs the two multisets. The radius integral is at most $O_p(T)$ times the $p/2$ power of the sum of squared coefficients. In cap measure the remaining cost is at most
$$
         O_p(X)\int_{b^4/2}^{X^\eta} M^{-p/4+o(1)}\,\frac{dM}M=o(X).
$$
The constants of the coefficient bound are independent of the prime cutoff. At $1/2\le M\le2$ the unit alone gives $c_pX+O_p(1)$ by direct integration, and $c_p>0$ since $\phi(1)=1$.

Consequently $\int |f|^p=(c_p+o(1))X$ in the cap measure. The relative group approximation gives the same for $Z$. On the unit region $W$ is exactly $4^p|\phi(1/M)|^p$ for every choice. This region carries $1-o(1)$ probability and has radius-constant density except at the two endpoints of each section. Displacing uniformly by at most one there costs $O_p(1/X)$ in total variation for the unit part. The other part costs $o(1)$. This proves (2).

**Why the quantifiers matter.** In this proof $\eta$ can be exponentially small in $p$, and the interpolation loses its margin as $q\downarrow p$. It gives no fixed rate for $p$ tending to infinity. Also the overlap in (2) is on the full cap. It would be invalid to infer it after conditioning on $M\ge b^4/2$, which deletes the entire leading term.

## The tenth-order implication

**CONDITIONAL on [Cen, Gao, Zhang and Zhang, arXiv:2610.21730v1, Theorem 1.1](https://arxiv.org/pdf/2610.21730v1#page=1).** Their input is the bound for the closed disk with squared radius $x$, all real $x\ge4$, $|P(x)|\ll_\epsilon x^{209/670+\epsilon}$. The [disk convolution](../cassidy_concentration_20261229/MIXED.md#two-exact-arithmetic-inputs) turns this into $|S_M(t)|\ll_\epsilon T^{\theta+\epsilon}$ for $t\asymp T\gg M$ with $\theta=2(209/670)-1/2=83/670$. The preprint is an input, not independently certified here. The [earlier moment transfer](../../../research/torus-hardy-peaks.md) uses this input on a different grid.

We obtain (1) at $q=2+1/\theta=836/83>10$. Fix $M$ and split $t$ dyadically. For $V\ge1$ the measure $\sqrt M\,dt$ of the part with $|S_M(t)|\ge V$ is at most
$$
     O_\epsilon\left(X^\epsilon\left[
        \sqrt M V^{-2}
        +T\min\{M^{3/8}V^{-19/2},\,M V^{-14}\}
                              \right]\right).                       \tag{3}
$$
The first alternative in the minimum is [the reciprocal Gram estimate at order three](../../../research/torus-hardy-synchronized.md#an-unconditional-bound-on-the-cap). For the second use the [same Poisson transformation](../cassidy_concentration_20261229/TURN.md#a-reciprocal-phase-in-the-gram-estimate), with $D=|t-t'|/\sqrt M\gg1$. The normalized Gram sum is a bounded-variation reciprocal exponential sum of length comparable to $D$ divided by $\sqrt D$, with phase parameter $MD$. The [elementary third derivative estimate](../cassidy_near_zero_20261229/ARITH.md#unconditional-cancellation-of-small-numerators) yields
$$
                O(M^{1/6}D^{1/6}+M^{-1/6}D^{1/3}).
$$
The first term dominates for $D\ll M^2$. In [the separated-site argument](../cassidy_six_20261229/ERROR.md#counting-the-high-values-before-integrating) take intervals of length $c\sqrt M V^{12}M^{-1} X^{-\epsilon'}$. They obey the restriction on $D$ by $V\ll M^{1/4}$. Taking $c$ sufficiently small and the divisor loss sufficiently below $\epsilon'$ lets the far correlations be absorbed. When the length is below the threshold for far pairs the near-pair bound alone applies. Each interval costs $\ll X^{\epsilon'}\sqrt M V^{-2}$ separated sites. Counting intervals and covering the set by resolution neighborhoods proves the other alternative, choosing $\epsilon'$ small relative to $\epsilon$.

After multiplication by $V^q$, the diagonal term fits $T\sqrt M X^{o(1)}$ by $(q-2)\theta=1$. In the minimum, the two height powers have opposite signs and meet at $V=M^{5/36}$. The exponent of $M$ there is $3/8+(5/36)(q-19/2)<1/2$. Lower heights below 1 use the second moment. Summing the levels and intervals and integrating in $M$ proves (1).

This calculation separates two limitations. At $p=10$ the off-diagonal estimate in (3) has slack. With the unconditional radius exponent $27/208$ the diagonal still allows a loss $T^{1/26}$. Improving the off-diagonal estimate alone cannot settle this step. The [exact rational checks](ordercheck.py) record these comparisons.

## Conditional improvement at a single point

**CONDITIONAL on the same pointwise input.** The joint parameter $F=t\sqrt M$ of the [moving second difference](../cassidy_bias_20261231/TURN.md) then has the bounds
$$
      |S_M(t)|+|U_M(t)|\ll_\epsilon (2F)^{1909/19548+\epsilon}
$$
in the same domain. The rough disk maximum exponent $\sigma_n$ is at most $1909/19548+o(1)$ by Euler comparison. This is an improvement in the joint coordinate only.

To reproduce the changes, take $\alpha=1909/19548$, $m=\log_F M$, $d=m/4-\alpha$, $m_0=2069/4887$, $d_0=40/4887$, so $3m_0-1=33d_0$ and $\theta(1-m_0/2)=\alpha$. The outer ranges $m\le4\alpha$ and $m\ge m_0$ use the absolute and radius bounds as before. On $4\alpha\le m\le 41/100$ use [the sixth derivative estimate](../cassidy_bias_20261231/CAP.md#the-longer-divisor-variable) with longer length at least $F^{m/2}$, requiring $3m-1\ge30d$, $m/2\ge30d$, $1/90\ge d$. On $41/100\le m\le m_0$ use the same fifth derivative bound as in the moving difference proof for longer length at least $F^{m/2+3d}$. For the remaining lengths $F^{m/2+v}$ with $0\le v\le3d$, use exactly its two boxes split at $v=d/2$. In particular the short side in the third box still has length at least $F^d$. All the affine margins on these domains are nonnegative by [the rational comparisons](ordercheck.out). The angular argument is unchanged. The sharp transfer there gives the same exponent for $U_M$. The original sharp sign exponent becomes $\alpha/(1-d_0)=1909/19388$ by the same harmonic cutoff.

**Evidence and scope.** Run `python3 -B ordercheck.py | diff -u ordercheck.out -` here. This verifies the affine endpoints, the crossover of the two large-value estimates and the moment exponents. It does not verify the preprint or give control at unbounded orders. The estimate used for the unconditional fixed-order result is the one through $262/27$.
