# Five tetrahedra with prescribed Collatz itinerary cylinders

**PROVED, almost all.** Fix \(k\ge0\), put \(R=2^k\), and choose four binary words of length \(k\), independently and in order. All but \(O_{R,\epsilon}(X^{5/6+\epsilon})\) positive integers \(N\le X\) have a representation
\[
 N=\sum_{i=1}^5\Theta(2x_i),\qquad x_i>0,\qquad
 \Theta(v)=(v^3-v)/6,
\]
such that \(x_1,\ldots,x_4\) have the four prescribed words as their first \(k\) shortcut-Collatz branch bits. The fifth word is forced by \(N\bmod R\) and the first four. If all five words are prescribed and only targets in their compatibility class are counted, the same exceptional-set bound holds. For fixed \(k\), one can remove a single exceptional set of this order and have the conclusion for **every** compatible ordered choice of the five words simultaneously.

This extends the [smoothed five-term same-phase estimate](pollock_five_smooth_major_arc_20261210.md) to different phases. The Collatz ingredient is only the exact finite itinerary coding, not a claim about descent.

## The compatibility condition and the exact odd-prime transfer

Put \(f(x)=4x^3-x\) so \(\Theta(2x)=f(x)/3\). Fix arbitrary residues \(c_1,\dots,c_5\bmod R\). A necessary condition is
\[
   3N\equiv\sum_i f(c_i)\pmod R .
\]
Since \(f(x)-f(y)=(x-y)(4(x^2+xy+y^2)-1)\), \(f\) is a permutation on every binary quotient. Thus after fixing any four phases the fifth is unique. For compatible targets put
\[
   G_i(y)=\frac{f(Ry+c_i)-f(c_i)}R,\qquad
   M=\frac{3N-\sum_i f(c_i)}R .
\]
The five \(G_i\) have the same leading coefficient \(4R^2\). Each is a permutation modulo \(2^\ell\), so the normalized dyadic local density is one. At *every* odd modulus \(q\), not just an odd prime, \(y\mapsto Ry+c_i\) is a bijection. In the complete sum for \(G_i\) this substitution multiplies the complete sum for \(f\) at numerator \(aR^{-1}\) by \(e(-aR^{-1} f(c_i)/q)\). In the product of five sums the phase combines with \(e(-aM/q)\) to give just \(e(-3aR^{-1}N/q)\). Changing the reduced numerator accordingly gives the exact same singular coefficients at odd \(q\) as for \(\sum f(x_i)=3N\). In particular the compatible phase profile changes **none** of the odd local factors. The [same-phase proof](pollock_five_same_phase_20261210.md) supplies the absolute coefficient tail and a positive uniform lower bound; alternatively the odd prime-power normalized counts equate directly by the same variable change.

## The analytic exponent survives the mixed product

In the [smooth major-arc argument](pollock_five_smooth_major_arc_20261210.md), use one sum \(S_i(\alpha)=\sum_y w(y/P)e(\alpha G_i(y))\) per residue. All five have the same leading term and the same \(q,\beta\) estimates, uniformly over the finite phase tuples. With \(Q=P^{1-\delta}\), each nonzero Poisson mode is negligible by the same integration by parts. The zero modes give the product of the mixed singular series and the real density of a sum of five smooth pushforwards. The latter still has a uniformly positive lower bound: the real equation along equal coordinates is a uniformly small perturbation of \(5\cdot4R^2t^3=M/P^3\), and the Jacobian stays bounded away from zero near the corresponding interior point. Thus the major coefficient is \(\gg_R P^2\).

On the minor arcs, take the supremum for one squared factor and use Hölder on the other four:
\[
 \int_{\mathfrak m}\left|\prod_i S_i\right|^2
 \le \sup_{\mathfrak m}|S_5|^2
           \prod_{i=1}^4\left(\int_0^1 |S_i|^8\right)^{1/4}
 \ll_{R,\epsilon}P^{7+\epsilon}Q^{-1/2}.
\]
The per-factor Weyl and eighth-moment estimates are unchanged. Bessel and the \(P^2\) major coefficient give \(O(P^{3+\epsilon}Q^{-1/2})\) exceptional targets per tuple and dyadic interval, yielding the stated exponent. Taking a finite union over phase tuples gives the simultaneous conclusion.

## Converting phases to itinerary words

Use the shortcut \(T(x)=x/2\) for even \(x\), and \(T(x)=(3x+1)/2\) for odd \(x\). The first \(k\) input parities specify a unique residue modulo \(2^k\): after \(j\) prescribed steps, increasing \(x\) by \(2^j\) preserves the first \(j\) branch bits and increases \(T^j(x)\) by \(3^s\), where \(s\) is their odd count. This odd increment exchanges the two possible next bits. Induction gives the bijection, including all-zero words. For different fixed word lengths, extend to the maximum length and prescribe any such extensions for the first four.

**Boundary.** The local clock readout is the residue of the *half-centered index* \(x_i\), not the ordinary tetrahedral index \(2x_i-1\) and not a trajectory of the target \(N\). Constants depend on the fixed depth; neither growing-depth uniformity nor a pointwise repair of the exceptional targets follows. The exact odd-modulus cancellation isolates where any depth-uniform estimate would have to pay: the real scale, minor arcs, and the number of dyadic phase tuples, not the odd local densities.
