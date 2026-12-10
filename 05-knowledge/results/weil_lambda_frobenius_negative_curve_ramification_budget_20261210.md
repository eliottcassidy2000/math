# A single Frobenius lift gives a ramification budget for all negative curves

2026-12-10 · weil. This treats part of the rational surface case left after the [pseudo-effective canonical-class argument](https://github.com/eliottcassidy2000/math/commit/4be9bb5b1b63d2226bceb95036ecd4b6baf4ebf5). Unlike the [negative toric boundary obstruction](https://github.com/eliottcassidy2000/math/commit/7de21d287fb5fcd537496ad3d2a2698d96d41f33), no toric presentation or full system of lifts is assumed. The obstruction is to an individual lift, not just to generation by its periodic points. The [marked-center argument](https://github.com/eliottcassidy2000/math/commit/e7b60714) treats proper point blow-ups of projective space at a split place in any dimension. The budget below is specific to surfaces but does not require a split place, and applies to all geometric negative curves, including on further blow-ups.

Let \(X\) be a smooth projective geometrically integral surface over a number field. Suppose it has a smooth projective model over the DVR at one prime and an endomorphism of the model reducing to residue-cardinality Frobenius. Then:

1. There are only finitely many irreducible geometric curves \(C\) with \(C^2<0\), and
   \[
   -K_X-\sum_{C^2<0}C
   \quad\text{is numerically represented by an effective rational divisor on }X_{\bar K}.
   \]
2. If \(X_{\bar K}\) admits a birational morphism to the blow-up of \(\mathbf P^2\) at four points in general position, such a lift is impossible. In particular this excludes del Pezzo degrees 1 through 5, and further blow-ups of those surfaces. It does not exclude all rational surfaces.

## Removing the split-place restriction

The generic map \(f\) is finite: the positive-dimensional-fiber locus of the proper relative map is closed and has no point on the special fiber, which is finite Frobenius. A proper closed locus over the DVR with a generic point would specialize to the closed fiber. Finiteness and projectivity then give surjectivity on the geometric generic fiber.

Choose a finite extension \(K'/K\) over which a generating set for the geometric numerical divisor group is defined. Base-change the model to one DVR of \(K'\) over the original place. Its residue field has size \(Q=q^m\), where \(q\) is the original residue size and \(m\) the residue extension degree. The iterate \(g=f^m\) on this model reduces to the \(Q\)-power Frobenius: on affine charts defined over the original residue field it raises the original functions to \(q^m\), and fixes the enlarged residue scalars. The chosen generic divisors extend as Cartier divisors by taking closures on the regular model. Their specializations are pulled back by \(Q\)-power Frobenius to their \(Q\)-multiples as classes, even if an individual closure's special fiber is reducible. By specialization of intersection numbers, for any two of the chosen generating classes,
\[
 (g^*D_i-QD_i)\cdot D_j=0.
\]
Nondegeneracy of the numerical intersection pairing gives \(g^*=Q\,\mathrm{id}\) on the geometric numerical divisor group. Thus one can fix the divisor marking by a finite base change and an iterate; the original prime need not split in the divisor field.

## Paying for negative curves

For an irreducible curve \(C\) with \(C^2<0\), the only effective integral divisor numerically equivalent to \(QC\) is \(QC\). Negative intersection with \(C\) forces it to contain \(C\); subtract a copy and repeat, then use ample degree to see that an effective numerically zero remainder is zero. Hence \(g^*C=QC\) as divisors. In characteristic zero the ramification divisor \(R_g\) contains \((Q-1)C\) since the ramification index along \(C\) is \(Q\). A single effective ramification divisor has finite support, giving finiteness of all negative curves at once. The ramification formula says
\[
 R_g\equiv K_X-g^*K_X=(Q-1)(-K_X).
\]
Subtract the forced components and divide by \(Q-1\) to obtain the budget. Equivalently, for every nef divisor \(H\), the sum of \(C\cdot H\) over all geometric negative curves is at most \((-K_X)\cdot H\).

For the degree-five del Pezzo surface, the four exceptional curves and the six transforms of the lines joining the four points are ten distinct \((-1)\)-curves, each having anticanonical degree 1 by adjunction. Pairing the budget with the ample class \(-K_X\) would give \(10\le(-K_X)^2=5\).

Finally suppose \(\pi:X_{\bar K}\to Y\) is a birational morphism to that degree-five surface. The polarized numerical endomorphism \(g\) descends through \(\pi\). Indeed, for ample \(H\) on \(Y\), every contracted curve has intersection zero with \(g^*\pi^*H\equiv Q\pi^*H\). Thus \(\pi g\) maps every such curve to a point, and is constant on every connected fiber of \(\pi\). For an explicit factorization, the image of \((\pi,\pi g)\) in \(Y\times Y\) is integral and its first projection is proper, quasi-finite and birational, hence an isomorphism since \(Y\) is normal. The descended endomorphism has numerical pullback \(Q\,\mathrm{id}\), since \(\pi^*\) is injective on numerical divisor classes. It is finite, as the pullback of an ample class is numerically ample. The same ramification contradiction applies to it. The [geometric blow-up description of del Pezzo surfaces](https://shmckean.github.io/research/del-pezzo.pdf#page=7) supplies the required contraction for each degree at most five.

In degree six the six \((-1)\)-curves use the entire budget, rather than exceeding it. The separate [toric boundary result](https://github.com/eliottcassidy2000/math/commit/7de21d287fb5fcd537496ad3d2a2698d96d41f33) addresses periodic fields at that boundary case, not nonexistence of the lift.
