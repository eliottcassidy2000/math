# Move the Hurwitz part over even cube sites

December 10, 2026. Builds on the [minus two-color construction](https://github.com/eliottcassidy2000/math/commit/1e21d962c0bb98577962adce1a4692a124c11818) and the [plus diagonal criteria](absolute_shtuka_two_odd_cube_glue_20261210.md). Instead of moving across the square coordinates, let the quaternion generators move inside many square sites whose square action is zero.

At the minimum total first-dyadic augmentation rank for a minus-type extraspecial group of order \(2^{1+2n}\), the signed central operator \(z-1\) on the residual lattice can have displacement \(2^{n-1}+2n-1\) for \(n\ge4\), and \(8\) for \(n=3\). These are exact maxima for equivariant gluing supported on the even square sites within the usual tensor detector and standard coarse blocks. They are lower bounds for unrestricted displacement.

Put \(m=n-1\). In the parity square detector the even vertices are sinks. The Hurwitz factor is \(H\) of dimension four, with invariant plane \(U\); quaternion differences \(A,B\) induce isomorphisms \(H/U\to U\), as does \(A+B\). The fixed space is the full even span tensored with \(U\), of dimension \(2^{n-1}\). Keep all of it. Our movable colors are tops \(H/U\) at marked even sites, so all their square differences are zero.

## Full marks

Choose \(m\) distinct even sites, each equipped with both Hurwitz top colors. Assign the two bottom directions of each site to distinct rows of square generators silent into that site, using each of the \(2m\) square rows once. A row for the \(i\)-th generator of bit type \(b\) is silent into an even site precisely when the site has bit \(b\) at coordinate \(i\); its live odd sources have bit \(b\) and flip that bit.

For even \(m\ge2\), choose \(m/2\) distinct complementary pairs of even sites. To each pair allot two coordinates (partition the \(m\) coordinates into pairs); the two sites use opposite bits in those coordinates. There are enough pairs because the even cube has at least \(m\) sites. For odd \(m\ge3\), first use the three sites with first-three bit strings \(000,011,101\) and zero suffix. Give them respectively the marked coordinate-bit pairs
\[
 ((2,0),(3,0)),\qquad ((1,0),(2,1)),\qquad ((1,1),(3,1)).
\]
For the remaining even number of coordinates, use complementary pairs of even suffixes with the common, unused prefix \(110\), allotting a disjoint pair of suffix coordinates to each pair. This uses exactly every square row once.

Put all square rows before the two quaternion rows in the coarse order. At full marks, the movable colors act only under \(A,B\) and their images land in earlier rows. Thus they lift to coarse character coordinates with zero diagonal. The assigned square rows cannot contribute a diagonal even for a detector vector *outside* the chosen glue: each was chosen silent into its site's bottom coordinate.

## One more color

If \(m\ge3\), there is a spare even site since \(2^{m-1}>m\). Keep one movable color \(h\in H/U\) there. Attach its two-dimensional bottom at that site to the two quaternion rows using independent dual marks \(\ell_A,\ell_B\) such that
\[
 \ell_B(Ah)=0,\qquad \ell_A A=\ell_B B.
\]
Take the nonzero functional annihilating \(Ah\) for \(\ell_B\), then set \(\ell_A=\ell_B BA^{-1}\). The functionals are independent because \(A+B\) is invertible. The first condition makes the earlier quaternion generator's difference land in its own row, not the later row; the second makes the two diagonal contributions cancel on *every* input at this site.

Map bottom directions at the remaining even sites to independent protected character directions. The coarse block interpolation realizes the prescribed triangular list of differences. Its diagonal is zero, so each movable color lifts with augmentation zero. All movable profiles are independent because \(A\) is injective there and all bottom coordinates are separately anchored. This gives an equivariant injection of the glue submodule. The half-glue construction preserves all proper-subgroup frames and tags every added direction by its independent displacement under \(z\). Any putative fixed residual frame is therefore represented before gluing, and its action differences must use the image of the glue. Coarse differences have no character coordinates, so only the plain assigned rows can be used. The sum of their diagonal entries is zero by square silence and quaternion cancellation; this contradicts augmentation one.

The even-supported dimension adds \(2m+1\) movable directions for \(m\ge3\), and \(2m=4\) for \(m=2\). For the upper bound in this restricted chart, project an arbitrary even-supported glue submodule onto the Hurwitz tops. Its dimension is at most \(2^{n-1}\) plus its projected dimension \(t\). The first quaternion generator is injective on all these tops, so its coarse rank must be at least \(t\); it is ordered no later than row \(2m+1\), and the coarse difference under it has at most that many rows. Hence \(t\le2m+1\); for \(m=2\) the top space itself has dimension only four. Both bounds are achieved above.
