# An exact top-bit defect in the dyadic linked-anchor repair

Use the common-frame experiment of [two linked shifts](https://github.com/eliottcassidy2000/math/commit/97d2c8b97882f0645cd9c120bc1633924e62869a) and the [simultaneous full-rail anchor](https://github.com/eliottcassidy2000/math/commit/018124c1b63fc587e0b6e89917a6681a9ba56a38). In rank \(g\), choose as anchors \(I\) and a symmetric \(D\) whose reduction has irreducible characteristic polynomial. At dyadic precision \(2^k\), \(k\ge2\), the two shifts do not in general fix the whole inertia matrix. They fix it modulo \(2^{k-1}\), and the **exact** remaining orbit is a linear commutator space in the top bit. One extra dyadic level recovers the original precision. Alternatively, one additional linked rank-one shift removes the defect at the *same* precision. At \(k=1\) the two original shifts already suffice.

## The surviving matrices over the nonreduced coefficient ring

The anchor shifts use a common uniformizer. Its Kummer class is nonzero mod 2 by valuation one, so some Galois element has odd uniformizer cocycle. Take differences between the linked Galois actions and cancel this unit. The \(I\) difference has image equal to the toric plane; a common comparison therefore preserves that plane and has upper-left block \(A\) with \(AA^{\mathsf T}=I\). The \(D\) difference gives \(AD=DA\). Here \(R=\mathbb Z/2^k\). Since a cyclic vector mod 2 lifts to a cyclic basis over \(R\), the centralizer is \(R[D]\), the length-\(k\) quotient of the unramified integer ring with residue field \(F=\mathbb F_{2^g}\). Every element is symmetric. Consequently the remaining condition is \(A^2=1\).

Modulo 2 there is only the identity solution. At \(k=2\) the solutions are \(1+2X\), \(X\in F\). At \(k\ge3\) they are exactly \(\pm1+2^{k-1}X\), \(X\in F\). Indeed lift to the unramified integer ring and write \(A=1+2Y\). Then \(A^2-1=4Y(Y+1)\). For \(k\ge3\), one of \(Y,Y+1\) must be divisible by 2; the other is a unit, so the divisible factor must vanish mod \(2^{k-2}\). The converse is immediate. In either case the sign is irrelevant to congruence.

For a pure uniformizer period matrix with exponent matrix \(B\), the congruence orbit at precision \(2^k\) is exactly
\[
\big\{B+2^{k-1}(X\bar B-\bar B X): X\in F\big\},
\]
where bars mean mod 2 and the commutator in characteristic two is also the sum. Necessity follows from the common comparison; sufficiency uses the block diagonal symplectic matrix from \(A\) and \(A^{-{\mathsf T}}\), with no shear. Different top-bit commutators give distinct exponents modulo \(2^k\). More generally, for the full period entries the same congruence acts on all Kummer coordinates; the upper shear changes only coboundaries and does not introduce further classes. Reducing the comparison one level down kills every commutator, so comparison over \(2^{k+1}\) recovers the class at \(2^k\).

## Exact ambiguity and a sharp witness

The kernel on \(F\) is \(F\cap\operatorname{Cent}(\bar B)\). It is a subfield: an element commuting with \(\bar B\) has its inverse commute as well. If the subfield has degree \(d\mid g\), the pure-uniformizer orbit has size \(2^{g-d}\). For any rank \(g\ge2\) take \(\bar B=ww^{\mathsf T}\) for some nonzero \(w\). A commuter in \(F\) must preserve its image line \(\mathbb F_2 w\); only the scalar subfield does so, since every nonzero field element acts invertibly. Thus the largest fiber is \(2^{g-1}\). All such residue matrices lift to positive definite forms by adding sufficiently large multiples of \(2^k I\).

In rank two at level 4, take \(D=\bigl(\begin{smallmatrix}2&1\\1&3\end{smallmatrix}\bigr)\) and \(A=I+2D\bmod4\). The positive forms \(\operatorname{diag}(5,4)\) and \(\bigl(\begin{smallmatrix}5&2\\2&4\end{smallmatrix}\bigr)\) are congruent via \(A\) modulo 4, and both anchors are preserved, but the forms differ mod 4. This exhibits finite loss without contradicting the full-rail result.

## Same-depth repair

Add another linked shift with exponent matrix \(vv^{\mathsf T}\) for a primitive \(v\). The surviving \(X\) must now commute with its rank-one reduction. As in the maximal-fiber argument, that forces \(X\in\mathbb F_2\); all resulting \(A\) are scalar square roots of unity and act trivially on every Kummer coordinate. Thus three shifts (four charts including the baseline) suffice at the same depth, using the first two anchors unchanged. This is an explicit repair of those anchors, not a general lower bound on how many different anchors would be needed.

The [scalar dyadic unit loss](tate-wild-unit-directional-precision-dyadic.md) suggested looking at nilpotent square roots instead of passing directly to the fraction field; [tournament rounded determinant traces](tournament-trace-determinant-quotient-kernel.md) suggested tracking the exact discarded digit; [marked tensor precision](marked-tensor-network-precision-and-character-support.md) suggested keeping the common action across coordinates. These are method analogies. No collision here is an assertion about unlinked charts or global descent.
