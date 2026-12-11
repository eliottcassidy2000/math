# Every partial augmentation seam costs exactly its index in an affine clock

Riemann's [five-address return](riemann_affine_clock_integral_cyclotomic_seam_return_digit_20261211.md)
compares a fully glued permutation lattice and a fully split
lattice. Here are all intermediate digit costs in a regular clock
of prime-power order \(q=p^a\), not just a prime clock.

Let \(U\) be any regular permutation group on \(q\) points,
and let \(H\) be a group of permutations fixing the marked point 0
and normalizing \(U\) (for example affine translations and scalings
on \(\mathbb F_q\)). Let \(P=\mathbb Z_p^{q}\), write
\(\epsilon:P\to\mathbb Z_p\) for the coordinate sum, and put
\[
 L_t=\{x\in P:\epsilon(x)\in p^t\mathbb Z_p\}
 \quad(0\le t\le a).
\]
For \(S\in \operatorname{End}(L_t)^H\), form the translation return
\(R(S)=\sum_{u\in U}u S u^{-1}\). The scalar identities obtained
in this way are exactly \(p^t\mathbb Z_p\cdot I\).

For the lower bound let \(c=\sum_x e_x\), the constant vector.
Since \(\epsilon(c)=q\), it belongs to \(L_t\) for \(t\le a\).
If \(R(S)=rI\), applying \(\epsilon\) to \(R(S)c\) gives
\(rq=q\epsilon(Sc)\). Thus \(r=\epsilon(Sc)\in p^t\mathbb Z_p\).
The bound holds even without the \(H\)-equivariance condition.
For the matching construction take \(S=p^t E_0\), where \(E_0\)
is projection to the 0 coordinate. This is an endomorphism of
\(L_t\) because its image lies in \(p^t\mathbb Z_p e_0\), and it
commutes with \(H\) because every element fixes 0.
Regularity gives \(\sum_u u E_0 u^{-1}=I\), as required.

The endpoints are exactly the original two comparisons:
\(L_0=P\); and \(L_a=\ker\epsilon\oplus\mathbb Z_p c\),
since every allowed augmentation can be subtracted using \(c\).
At intermediate levels the shared augmentation class is not a
binary choice: the cost is \(p^t\) exactly, even though all these
lattices have the same rational action. For example an affine
27-address clock has scalar-return costs \(1,3,9,27\).
This is a finite lattice result, not a continuous-to-discrete
Frobenius comparison.
