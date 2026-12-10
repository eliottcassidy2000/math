# Every mixed modulus in one literal interleaved tournament word

December 10, 2026.

**Theorem.** Let \(M=2^a m\) with \(m\) odd. Every residue modulo \(M\) which is odd when \(a>0\) is the Hamilton-path count modulo \(M\) of a literal strong tournament. For \(a\ge1\) a uniform vertex bound is
\[
 O\big(2^a+(a+1)^2\log(2m)\big).
\]
At \(a=0\) use [the O(log m) theorem](hadamard_interleaved_all_odd_moduli_20261210.md). The odd and dyadic parts are prescribed **simultaneously on the same tournament**. The bound is logarithmic in the odd part, but not yet polylogarithmic in the dyadic part. Nor does it give the prescribed count as an absolute integer.

## Set the dyadic digit in the coordinate that can be frozen

Use [Hardy's small dyadic prefix](hardy_interleaved_dyadic_missing_wedge_repair_20261210.md): the state starts at \(v=(9,80)\) or \(v'=Fv=(1859,17800)\), with
\[
 F=\begin{pmatrix}11&22\\200&200\end{pmatrix},\qquad
 C=\begin{pmatrix}5&10\\64&64\end{pmatrix}.
\]
But after repeating \(C\), read **\(D\)** rather than \(D+U\). For either seed \(D_j=c\lambda^j+d\mu^j\), with integral \(2\)-adic coefficients by distinct parity of the roots. As in Hardy's calculation, \(\lambda\equiv5\bmod8\), \(v_2(\mu)=6\), and \(D_1\equiv5D_0\bmod8\). Thus \(c\equiv D_0\bmod8\), respectively 1 and 3, and after the same burn-in the two rails give exactly all odd residues modulo \(2^a\). For \(a<3\), work at 3 bits and reduce. The exponent cost is \(O(2^a)\).

The resulting pair is unimodular modulo **every odd m**, including primes dividing one of the prefix determinants. The initial state \(v=(9,80)\) is primitive. The only odd divisors of \(\det(F)=-2200\) are 5 and 11; \(v'\) is \((4,0)\bmod5\) and \((0,2)\bmod11\). The only odd divisor of \(\det(C)=-320\) is 5. Both prefix choices start at \((4,0)\bmod5\), sent by \(C\) to \((0,1)\); thereafter \(C\) multiplies the nonzero second coordinate by 4. Thus no odd prime is ever lost.

## Make the odd-word engine preserve that dyadic digit

Append \(a\) ordered transitive sinks, keeping the current root. The state changes by \((D,U)\mapsto(D,2^aU)\); this freezes \(D\) and clears \(U\bmod2^a\), while preserving the unimodular odd pair. Use the two-singleton graft letter with transitive suffix of size \(a\) or \(a+1\):
\[
 X_a=\begin{pmatrix}1&2\\2^{a+1}&2^{a+1}\end{pmatrix},\qquad
 Y_a=\begin{pmatrix}1&2\\2^{a+2}&2^{a+2}\end{pmatrix}.
\]
Each letter leaves \(D\bmod2^a\) unchanged and \(U\equiv0\bmod2^a\); the final strong completion reads \(D+U\), so it preserves the dyadic prescription. The only remaining target is \(D+U\bmod m\).

For each \(a\) the same fixed **integral** positive-expansion subsystem is reachable by short signed words. Set \(D_*=(Y_aX_a^{-1})^{-1}=\operatorname{diag}(1,1/2)\) and \(A_*=D_*^{a+1}X_a=\left[\begin{smallmatrix}1&2\\1&1\end{smallmatrix}\right]\). The fixed integral generators are
\[
 L(6),\quad U(12),\quad A_*U(12)A_*^{-1}
 =\begin{pmatrix}13&-12\\12&-11\end{pmatrix}.
\]
The same two balanced shear identities give the first two, with all three represented by signed words of length \(O(a+1)\) in \(X_a,Y_a\). The third is unipotent and has nonzero diagonal first jet mod 3. The [all-odd proof](hadamard_interleaved_all_odd_moduli_20261210.md) therefore gives the same image and orbit structure for this integral subgroup, with exactly the same proof: the entire special linear group away from 3, and the principal kernel at 3. This subsystem is independent of \(a\), so its [Bourgain–Varjú](https://arxiv.org/abs/1006.3365) spectral gap is independent of \(a\).

On unimodular pairs, add the two signed physical generators to that fixed gap subsystem. If \(3\mid m\), decompose functions into fiber means on the eight nonzero ternary pairs and zero-mean fluctuations inside the fibers. Each generator preserves the decomposition. The fixed subsystem supplies a uniform gap on the fluctuations. On the means the two physical generators reduce to the same two permutations as previously, possibly exchanged depending on the parity of \(a\); they give a connected finite graph on the eight states, hence a uniform gap there as well. Without a ternary factor there are no nonconstant fiber means. Thus this enlarged symmetric alphabet has an absolute edge expansion on the whole primitive-pair space.

For a set \(B\) occupying at most half of that space, some generator of the enlarged alphabet displaces \(\gg |B|\) points. Substituting its signed description of length \(O(a+1)\) and telescoping symmetric differences gives a physical letter moving at least \(\gg |B|/(a+1)\) points out of \(B\); inverse letters have the same boundary cardinalities as their forwards. Accordingly the forward and reverse positive reachable balls each exceed half the space after \(O((a+1)\log(2m))\) layers, since the space has at most \(m^2\) points. They intersect. Apply this from the actual calibrated pair to \((r-1,1)\bmod m\) to obtain one positive word. Each letter costs \(O(a+1)\) vertices. This proves the stated joint bound. All operations preserve the property that the marked root reaches the other vertices, and the final singleton graft is strong.

This is a triangular ordering of the two arithmetic tasks: set the delicate coordinate first, then use a family whose first update cannot alter it. Neither branch is merely a modular surrogate for the other.

The companion JavaScript replay checks all 5,940 admissible targets in its finite mixed-modulus bank.
