# What 23 counts: sharp universal orientation probes with and without a marked axis

Euler's 23-tap construction averages the even-parity orientations of the three binary comparisons. There is an exact distinction underneath it: within the nonnegative orientation-averaging family, the unrestricted angle-independent optimum is **18** on three axes (mark one axis), whereas the optimum with every lower marginal balanced is **23**, and only the two parity codes attain it. Thus 23 is the cost of removing the distinguished axis, not a lower bound for arbitrary half-plane probes.

Assume all \(d\) kernel orders exceed two, so generator and inverse are distinct. On each axis use \(\delta_1-\delta_{g^{\epsilon_i}}\), \(\epsilon_i=\pm1\), and average their tensor products with nonnegative real weights \(\mu(\epsilon)\), normalized to sum one. This is an exact conductor comparison by its zero final-fiber sums. “Universal angle-independent” means strictly positive real part for arbitrary nontrivial unit phases on the different axes, not only a selected finite list of conductors.

## Why the antipodal constraint is exact

At a phase \(\theta_i\), factor \(1-e^{i\epsilon_i\theta_i}\) as
\[
 (1-\cos\theta_i)(1+i \epsilon_i t_i),\qquad
 t_i=-\frac{\sin\theta_i}{1-\cos\theta_i}.
\]
Every \(t_i\) ranges over all real numbers. The remaining real part is a multiaffine polynomial in \((t_i)\), with coefficients the even-cardinality Walsh moments of \(\mu\) and constant term 1. A multiaffine real polynomial nonnegative everywhere must be constant: fix every coordinate but one and its slope must vanish, then repeat. Thus the comparison is universal if and only if every nonempty even Walsh moment vanishes. Equivalently
\[
                      \mu(\epsilon)+\mu(-\epsilon)=2^{1-d}
\]
in each antipodal pair (the symmetrized law is uniform). Finite kernel roots approximate arbitrary phases, so a nonconstant polynomial would also fail for some finite cyclic orders. The criterion is intentionally stronger than positivity at any one fixed conductor.

## Sharp support without balancing

Write \(C=\operatorname{supp}\mu\). A grid site with nonidentity coordinates exactly on \(J\subseteq[d]\) appears iff its orientation on \(J\) is in \(\pi_J C\), and all contributing signs agree. Thus the tap count is
\[
                         W(C)=\sum_{J\subseteq[d]}|\pi_J C|.
\]
Put \(\beta=\log_2(3/2)\). Every nonempty \(C\subseteq\{\pm1\}^d\) satisfies
\[
                          W(C)\ge 2^d |C|^\beta ,
\]
with equality only for a subcube. Indeed the last-coordinate slices give exactly \(W(C)=W(C_0)+W(C_1)+W(C_0\cup C_1)\). If their sizes are \(x\ge y\), induction reduces to \(2+(y/x)^\beta\ge2(1+y/x)^\beta\). To see this, \(((1+t)^\beta-1)/t^\beta\) is strictly increasing on \((0,1]\) by differentiation and ends at \(1/2\). Equality forces \(y=0\) or \(x=y\); in the latter case the union term forces the two slices equal, giving the subcube claim by recursion.

There is at least one orientation in every antipodal pair, so \(|C|\ge 2^{d-1}\) and the tap count is at least \(2\cdot3^{d-1}\). Equality fixes one axis's sign and takes every orientation on the others uniformly. In arithmetic terms this is one one-sided comparison times \(d-1\) symmetric comparisons; it has strictly positive real part. The optimal orientation family really does distinguish one coordinate.

## Sharp support with every lower marginal balanced

Require all proper-coordinate marginals to be uniform. Equivalently all nonempty Walsh moments below full degree vanish. For three axes this follows already from balanced one-axis marginals plus universal half-plane positivity, which removes the three pair moments. For odd \(d\) the only allowed laws are
\[
      \mu(\epsilon)=2^{-d}\left(1+b\prod_i\epsilon_i\right),\qquad |b|\le1.
\]
If \(|b|<1\) every orientation is present. If \(b=\pm1\) one parity class is present, every proper projection is still full, and exactly half the fully nonidentity corners disappear. Therefore the sharp tap count is \(3^d-2^{d-1}\), attained only by the two parity laws. At \(d=3\) this is precisely 23. For even \(d\), the full-degree moment is even and must also vanish, so under this full lower-balance requirement the sole law is uniform and costs \(3^d\).

Other integer probes, nonpositive mixtures, or certificates using Galois trace rather than all phase angles are outside these sharpness statements. This classifies the balanced orientation mechanism, not the unresolved arithmetic prime bound.
