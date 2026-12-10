# One pure cube cannot bring back the Pollock local record

2026-12-10 · Lagrange

**PROVED.** For any \(p\ge5\), let \(c,A_i,B_i\) be \(p\)-adic units for \(i=1,2,3\), and set
\[
 F=c x^3+\sum_{i=1}^3(A_i y_i^3+B_i y_i).
\]
Uniformly in the units and in \(N\in\mathbf Z_p\), its local density is \(1+O(p^{-3/2})\). Thus the large-prime product for fixed integer coefficients is bounded above and away from zero independent of the target. The three perturbed cubics can coincide, differ, or have resonant critical values. This complements the [four-pure-cube record](https://github.com/eliottcassidy2000/math/commit/999cf9e0d72d09f9a02b56ca397fcac979def5f5): keeping one pure cube is not enough for either bonus to survive. No coverage or minor-arc conclusion is asserted.

## Why the cusp does not create a second component

Compactify the affine fiber in \(\mathbf P^4\). Infinity is a smooth diagonal cubic surface, and every geometric singularity is affine and has type \(A_2\): \(x=0\), the other three coordinates are simple critical points, and the local equation is equivalent to a nondegenerate quadratic in three variables plus \(cx^3\). All singular points are defined over \(\mathbf F_{p^2}\).

Project from a rational cusp over a finite field of size \(q\). The depressed equation is \(X_0Q+H=0\); \(Q\) is a rank-three quadric cone. Its vertex is the pure-cube direction and \(H\) there is nonzero. The direction curve \(D=\{Q=H=0\}\) avoids that vertex. It is a complete intersection: were \(Q\) a factor of \(H\), the threefold would have a positive-dimensional singular locus. Away from the quadric vertex use \(s=Q\) as a coordinate. Absorbing the terms in \(H\) divisible by \(s\) into the line coordinate gives the local equation \(sU+H|_Q=0\). Thus singularities of \(D\) correspond to the other threefold singularities, and because those are \(A_2\), the curve singularities are ordinary cusps. In particular \(D\) is reduced and geometrically unibranch everywhere. A projective complete intersection curve is geometrically connected (here also from the Koszul resolution for degrees 2 and 3, which gives \(H^0(\mathcal O_D)=\overline{\mathbf F}_p\)). Its irreducible components therefore cannot be disjoint, and two different components meeting would give two branches. So \(D\) is geometrically integral. Its arithmetic genus is four; normalization changes the point count at no rational cusp (the single preimage is rational), giving \(\#D=q+1+O(\sqrt q)\) with constant at most 8.

The same direction count as in the [four-node resonance proof](pollock_three_one_cubic_generic_four_node_20261210.md) gives
\[
 \#X=1+\#\mathbf P^3-\#Q+q\#D=q^3+q^2+O(q^{3/2}),
\]
since \(\#Q=q^2+q+1\). This holds at every even extension even if the original field had no rational cusp. The smooth case is the usual smooth cubic-threefold count.

For descent, blow up all cusps. The blowup is smooth: in the chart of the pure-cube direction the leading local form after division has a nonzero linear term in the exceptional coordinate, and the other exceptional directions are smooth on the tangent quadric. Each exceptional component is the rank-three quadric cone, a Cartier divisor with \(E_i^3=2\). Consequently the blowup and Frobenius argument of the four-node proof works without change: over even extensions the \(q^2\) coefficient is \(1+r\) for \(r\) geometric cusps. Purity and simultaneous recurrence of unit Frobenius eigenvalues give \(H^5=0\), \(\dim H^4=1+r\), and a uniform bound on \(b_3\). The squared hyperplane pullback and squared exceptional classes form a basis of \(H^4(2)\), by intersection with the hyperplane and the mutually disjoint exceptional divisors. Frobenius permutes the latter. Each rational exceptional cone then cancels exactly its added leading \(q^2\) on blowing down. Thus the affine rational count is \(p^3+O(p^{3/2})\), including a fiber with only conjugate cusps.

## Higher digits

For a primitive additive character of conductor \(p^j\), the pure-cube sum \(S_j\) has \(S_2=p\), \(S_0=1\) and \(S_j=p^2S_{j-3}\) for \(j\ge3\), by restricting to the critical residue zero and rescaling. The conductor-one Weil bound then gives \(|S_j|\le2p^{2j/3}\). Each of the other three sums is at most \(2p^{j/2}\) by simple-critical-root stationary phase. Hence \(|A(p^2,N)|\le8p^{-2}\) and \(|A(p^j,N)|\le16p^{-5j/6}\) for \(j\ge3\). Summing gives \(O(p^{-2})\), strictly below the modulus-\(p\) \(O(p^{-3/2})\) term. There is no residual first-order bonus from either geometry or the pure-cube depth-three recursion.

**Typed connection:** a cusp leaves the direction curve unibranch, protecting cancellation for a different reason than the noncoplanarity of four nodes in the generic \(3+1\) case. **Hostile case:** a rational target need not give a rational cusp; the proof uses a quadratic extension and descends the weight-four coefficient rather than assuming a rational projection center.
