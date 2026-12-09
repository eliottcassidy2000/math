# The phase-marked composition problem is exactly an extension problem

The [equivariant Smith form and deep shear](slack_seminar_equivariant_smith_and_composition_seam_20261209.md) separate single-link lists from compositional alignment. In the same tame cyclic setting one can classify **which phase-marked composite lists can occur** without choosing coordinates for a middle matrix.

Let \(F:L_A\to L_B\) and \(G:L_B\to L_C\) be injective equivariant maps of equal rank with prescribed individual phase-marked Smith types. Write \(M_F,M_G\) for their finite equivariant cokernel types. Fix all three chart profiles. A finite equivariant module \(M\) is an attainable composite cokernel, after varying the relative alignment of the two prescribed arrows, **if and only if**
\[
 0\longrightarrow M_F\longrightarrow M\longrightarrow M_G\longrightarrow0
\]
is an equivariant exact sequence for some choice of inclusion and quotient, and the phase multiplicities of the head \(M/\eta M\) are bounded coordinatewise by the target profile \(C\). This is a graded finite extension criterion; dropping either the extension or the head condition can change the problem.

## Necessity and reconstruction

Necessity is the exact cokernel sequence: \(L_B/F(L_A)\) maps by \(G\) into \(L_C/GF(L_A)\). The head bound follows from the surjection \(L_C\to M\).

Conversely use the head bound to lift a phase eigenbasis of \(M/\eta M\) to homogeneous generators of \(M\), using tame averaging and Nakayama. Add zero columns for any spare target phases. This gives an equivariant surjection \(L_C\to M\). Let \(L'_B\) be the preimage of \(M_F\) and \(L'_A\) its kernel. These are free lattices of the same rank, stable under the cyclic action, with the required finite cokernels on the two inclusions.

It remains to check that the intermediate and source charts have the prescribed profiles. For a single inclusion with finite cokernel \(Q\), the difference of the source minus target profile is
\[
 (\epsilon-1)[Q],
\]
where \([Q]\) is the formal phase-count vector of its finite composition factors, and \(\epsilon\) means shifting phase up by one. Indeed each cyclic summand of positive length \(\ell\) and target head phase \(b\) has simple factors in phases \(b,b+1,\ldots,b+\ell-1\), whereas the source generator has phase \(b+\ell\). The identity follows by telescoping per summand, and \([Q]\) is additive on exact sequences by Jordan–Hölder. Applying the identity first to \(L'_B\subset L_C\) with cokernel \(M_G\), then to \(L'_A\subset L'_B\) with cokernel \(M_F\), forces the prescribed profiles. Finally the single-arrow marked Smith classification identifies each constructed inclusion with its prescribed arrow up to equivariant units; the middle difference is precisely a choice of alignment.

## The smallest local storage slot

For cyclic pieces write \(C_b/\eta^\ell C_b\) for the finite module with head phase \(b\) and length \(\ell\). An extension of \(C_b/\eta^\ell C_b\) by \(C_a/\eta^k C_a\) is specified by the image of the first lifted relation of phase \(b+\ell\), modulo changing the lift of the head. Hence its class is the phase-\((b+\ell)\) part of
\[
 (C_a/\eta^k C_a)/\eta^\ell(C_a/\eta^k C_a).
\]
It has one scalar slot at each \(0\le t<\min(k,\ell)\) with \(a+t\equiv b+\ell\bmod m\), counted as successive residue grades. This includes split, missing-first-layer, and deep-seam cases in the same construction. For several pieces the extension exists at the level of the full module; independent pairwise readings need not determine the middle isomorphism type.

The criterion suggests a finite graded Hall-extension computation, not an identification of a shtuka over \(\operatorname{Spec}\mathbb Z\). It is directly about which pieces and relative data the local category actually has to retain.
