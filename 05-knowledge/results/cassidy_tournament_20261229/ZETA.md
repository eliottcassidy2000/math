# The analytic third problem on exactly the same shell grid

**PROVED with cited inputs.** The concurrent [Hardy return note](../../../research/torus-hardy-grid.md#the-three-observables), commit `697e8e214e`, identifies the zeta mean-square error as the analytic companion of the circle and divisor errors. The [sphere construction](SPHERE.md) addresses the geometric reading of the third problem. Here is the analytic transfer to [the one-sided energy criterion](ENERGY.md). It does not need a limiting distribution or an assumption about independence.

Write
$$
 A(t)=\frac1{2\pi}\int_0^{2\pi t}|\zeta(1/2+iu)|^2\,du,\qquad
 M(t)=t(\log t+2\gamma-1)+1/2,\qquad Z(t)=A(t)-M(t)+1/2 .
$$
This gives $2\pi Z(t)=E(2\pi t)$ in the conventional notation for the zeta error. The $1/2$ in $M$ is for the first mean. Use the same $\delta$, grid $\mathcal I_X$, and $b_h(A;y)=2A(y)-A(y-h)-A(y+h)$ as in [the finite-count test](ENERGY.md). This time the bands carry integrals.

1. Unconditionally, for every $\nu>0$,
$$
        \sum_{(h,y)\in\mathcal I_X}|b_h(A;y)|^2\ll_\nu X^{1+\nu}.
$$
2. The target $Z(t)\ll_\epsilon t^{1/4+\epsilon}$ for every $\epsilon>0$ is equivalent to
$$
   \sum_{(h,y)\in\mathcal I_X}\left(X^{-1/4}[b_h(A;y)]_+\right)^{2q}
       \ll_q X^{1/2+\delta}
$$
for an unbounded subsequence of the same angular denominators. Adding this nonnegative sum to the analogous sums for $P_0,P_1$ of [the switch calculation](ENERGY.md) gives one criterion for all three estimates together. This does not establish an implication from one conjecture to another.

## Analytic inputs and discrete sampling

**CITED.** [Ivić, section 6](https://arxiv.org/pdf/1010.1073#page=12) gives $\int_0^U(E(t)-\pi)\,dt=O(U^{3/4})$, so the primitive of $A-M$ has exactly the bound used in [the one-sided proof](BLOCKS.md). The integrand defining $A$ is nonnegative. The derivative and curvature of $M$ satisfy the hypotheses there.

**CITED.** Use [Jutila's increment bound as given by Ivić immediately after (1.8)](https://arxiv.org/pdf/0707.1756#page=3). On intervals of length comparable to $X$, at arguments comparable to $X$, it gives
$$
  \int_{X/4}^{4X}|Z(t+k)-Z(t)|^2\,dt
     \ll_\nu X^\nu(Xk+X^{2/3}k^{4/3})\ll_\nu X^{1+\nu}k
           \quad(1\le k\le H).
$$
This uses finitely many dyadic pieces and the change of variables $u=2\pi t$, with increment $2\pi k$.

There is a sampling issue since the input is a real integral. For $n\le t<n+1$, monotonicity gives
$$
 |Z(t)-Z(n)|\le A(t+1)-A(t-1)+O(\log X)
   \le |Z(t+1)-Z(t-1)|+O(\log X).
$$
Squaring and integrating controls the total sampling loss on the integer cells by $O_\nu(X^{1+\nu})$, using the increment bound at length two. The same applies on the cells translated by $k$. Insert $Z(t+k)-Z(t)$ between these two endpoint errors. It follows that the sum of squared integer increments at step $k$ on $[X/2,3X]$, enlarged by $H$ on both sides, is $O_\nu(X^{1+\nu}k)$. Therefore the sum of squared second differences of $A$ there has this bound too, since the main term costs only $O(k^2/X)$ per difference.

Apply [the exact dyadic averaging identity (4)](ENERGY.md#2-sampling-a-sparse-grid-without-averaging-its-phase). The finitely many logarithmic factors can be absorbed by starting with a smaller $\nu$. This proves assertion 1. For assertion 2 use the largest summand in one direction and bound all but two factors of the summand in the maximum norm in the other. Choose $\nu<\delta/2$ and the pointwise loss below $\delta/(4q)$. The same [interpolation proof](BLOCKS_SHARP.md) applies, since it requires monotonicity only, with no integrality assumption.

## Robustness of the angular choice

The [companion geodesic construction](../../../research/torus-cassidy-constant.md#from-two-arcs-to-a-variance) supplies a distinct turn $80.0388716759\ldots$ matching the **literal prefix**, using a finite series at order 80. The name $C$ here continues to refer to the eight-place [projection calibration](ANGLE.md).

Every turn $T$ in $(80.0388,80.039)$, including both conventions, has the same 25-step decision. Indeed $25(T-80)<0.975$, $26(T-80)>1.0088$, and the permissible distance in tournament units is $T\arccos\rho/(2\pi)=T\rho/T(\rho)\in(0.996,0.998)$. The [80-sample minimum](SPHERE.md#an-actual-minimum-for-the-first-harmonic) also holds throughout this interval by its proof. If $T$ is irrational then the denominators of $1/T$ are unbounded, which is all the energy equivalence needs. This stability explains why a finite return test cannot by itself select one of the conventions.
