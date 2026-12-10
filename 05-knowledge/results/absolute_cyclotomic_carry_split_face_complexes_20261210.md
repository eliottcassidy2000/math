# One cyclotomic coordinate gives split marked face complexes at every prime-grid vertex

2026-12-10. Extend [Shannon's single-section cyclotomic survival construction](https://github.com/eliottcassidy2000/math/commit/25bd8b8f317075045be01b3c8b2121af1df57dba) to arbitrary decreasing face grids. This uses one transverse polynomial coordinate in addition to the coordinates naming faces. It complements the [symmetric-ghost construction with coherent integral retractions](https://github.com/eliottcassidy2000/math/commit/23f25c86): the retractions here are integral at each vertex separately; no compatibility of the retractions with the power arrows is claimed. The marked inclusions themselves do commute with power arrows.

## Tags indexed by whole statuses

Use the active valuation vector \(a\) of the earlier construction. Write \(\Delta_a\) for the face complex at that status, increasing with active coordinates. Require \(\Delta_0\) void; any finite input rectangle can be embedded by extending all axes one step and putting the void complex whenever a new terminal step has been taken.

For every nonzero \(u\) with nonvoid \(\Delta_u\), choose a trigger \(i(u)\) with \(u_i>0\) and **two** auxiliary primes \(\lambda_u,\mu_u\), different from all marked primes and from every other private prime. In the earlier formula for \(R_u\) replace its private prime by \(\lambda_u\mu_u\). Use a single polynomial \(f\) from the same lcm recipe:
\[
 R_u=\lambda_u\mu_u\prod_{j\ne i(u):\,u_j>0}p_j^{e_j-u_j+1},
 \qquad
 f(w)=\operatorname{lcm}_{u,\,j\ne i(u):\,u_j>0}
       (w^{R_u/p_j^{e_j-u_j+1}}-1).
\]
At status \(a\) and named support \(J\) impose the polynomial
\[
 F_{a,J}(w)=\operatorname{lcm}_{u:\,J\in\Delta_u,\ a_{i(u)}\ge u_{i(u)}}(w^{R_u}-1).
\]
A larger support can only remove eligible tags, so its polynomial divides that of any smaller support. On the transverse affine zero chart generate the residue ideal by \(x_JF_{a,J}(w)\) for all \(J\), where \(x_J=\prod_{i\in J}x_i\). Use the corresponding zero divisors and polynomial divisors on the proper product of projective lines.

These ideals obey the carry product: a tag eligible at a union of supports is eligible by support at both original supports, and if it triggers at a sum of residues then it triggers at one of the summands. Thus its factor divides the product of the two source polynomials. The power map shrinks the active vector, preserves supports, and substitutes \(w^N\) in each polynomial; each remaining factor divides the new source polynomial. This verifies the proper finite algebra and the commuting absolute power lifts, as in the single-section case.

At a weight-zero named transverse face \(J\), the residue quotient is \(\mathbf Z[w]/F_{a,J}\): only generators of support contained in \(J\) affect the zero weight, and their polynomials are all multiples of \(F_{a,J}\), one of them being exactly that generator. The same assertion holds over every coefficient ring by monicity. As in the earlier proper Čech computation, the finite \(w\)-divisors are supported away from infinity; the last-factor twist reads the named \(z\)-power with no higher cohomology. Thus the weight-zero complex in the \(x_i\)'s has these quotient modules as its face terms and quotient maps as its restrictions. Transverse and last-coordinate twists are increased under the powers as before.

The mark at the vertex of exponent \(N\) is the class of \(f(w^N)z^N\) in each face term where it is nonzero. The cyclotomic divisibility test says that this happens iff \(J\in\Delta_u\) for some \(u\le a\), equivalently \(J\in\Delta_a\). Taking \(u=a\) proves the latter direction directly. Thus the augmented simplicial cochains of \(\Delta_a\) embed as the marked subcomplex, with coefficients times this one mark. All named power maps on the inclusions are the required simplicial restrictions.

## An integral retraction at each vertex

For a fixed nonvoid \(\Delta_a\) use the private factor
\[
 P_a(w)=\prod_{\substack{d\mid R_a\\ \lambda_a\mu_a\mid d}}\Phi_d(w).
\]
For every face \(J\in\Delta_a\), the common polynomial \(P_a\) divides \(F_{a,J}\) because the tag \(u=a\) triggers. Moreover the class of \(f(w^N)\) in \(\mathbf Z[w]/P_a\) is primitive: it stays nonzero modulo every prime \(\ell\). Here is the check.

Over characteristic \(\ell\), take a primitive root of order \(R_a/\ell^{v_\ell(R_a)}\). At least one of the two private primes survives in this order, so no term from another tag vanishes there. Terms from tag \(a\) each miss at least one required \(p_j\)-power in their exponent after multiplying by \(N\), since \(u=a\) at the marked status. If \(\ell\notin P\), this missing factor is prime to \(\ell\), and none of those terms vanish at the chosen root either. If \(\ell\in P\), such a term either misses a prime-to-\(\ell\) factor or has root multiplicity strictly smaller than \(\ell^{v_\ell(R_a)}\) because it misses an \(\ell\)-power. The product \(P_a\) has exactly the latter full multiplicity at this primitive root: its included cyclotomic layer contains the whole \(\ell\)-power tower over the prime-to-\(\ell\) index, since both private primes are different from \(\ell\). Otherwise, when \(\ell\) itself is private, \(P_a\) still has the chosen root (with positive multiplicity), and the preceding nonvanishing argument applies. Taking the lcm of the source terms cannot increase the maximum root multiplicity among them. Thus \(P_a\) does not divide \(f(w^N)\) modulo any prime.

The monic quotient \(\mathbf Z[w]/P_a\) is finite free over \(\mathbf Z\). Primitivity supplies a \(\mathbf Z\)-linear functional sending the mark to one. At every face \(J\in\Delta_a\), compose the quotient to this **same** \(\mathbf Z[w]/P_a\) with that functional; use zero on absent faces. If both faces are present, this commutes with restrictions because the polynomial quotient through \(P_a\) is common. If the target face is absent the comparison is zero, and a present target cannot have an absent subface. Hence these maps give a cochain retraction, not merely a splitting on individual coefficients. In particular the marked cohomology is a direct summand at each vertex over \(\mathbf Z\), and the chosen splitting remains valid after any coefficient base change. The use of a different private tag at another vertex is why this argument does not assert that the retractions commute with Frobenius.

These proper models use cyclotomic divisors, not monomial ideals or actual absolute shtukas. The same private-factor method does not by itself describe the ambient cohomology.

Archive draws: [simultaneous physical fork lifts](https://github.com/eliottcassidy2000/math/commit/6af4cd4a) for keeping a single construction compatible with many moduli; [metagraph transport](https://github.com/eliottcassidy2000/math/commit/b9edc1fc) for using the same quotient map across all neighboring faces; [three-rail carry control](https://github.com/eliottcassidy2000/math/commit/21a35e0d) for separating the independent safeguards at bad primes.
