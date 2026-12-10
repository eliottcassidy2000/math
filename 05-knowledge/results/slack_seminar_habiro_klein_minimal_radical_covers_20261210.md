# Exact minimal witness covers for the two Klein failures

December 10, 2026. This turns [Hadamard's radical multiplicities](habiro_klein_missing_class_exact_radical_profiles_20261210.md) into sharp cover numbers. In a fixed nonzero missing coset, the smallest collection of its rank-two witnesses whose radicals cover all nonzero directions is
\[
\begin{array}{c|c}
\text{persistent defect one}&p^2+2p-1\\
\text{anisotropic defect two}&p^2+p.
\end{array}
\]
These are finite linear-algebra covers of a missing class, not actual conductor realization.

In the anisotropic case all nonzero vectors outside the marked plane J have exactly one witness. No witness can have radical equal to J: alternating forms with radical J occupy one nonzero line of \(\Lambda^2(V/J)^*\), and that line already lies in the annihilator subspace S, disjoint from the missing coset. Thus every witness has an outside vector and all p²+p witnesses are mandatory.

In the persistent case put the pencil into \(\langle e^1\wedge e^2,e^1\wedge e^3\rangle\). Put \(H=\ker e^1\) and \(J=\ker e^1\cap\ker e^2\cap\ker e^3\). The part of the annihilator modulo its pencil is a line \(\langle e^1\wedge e^4+a e^2\wedge e^3\rangle\) with \(a\ne0\). A missing representative annihilates the tame pencil, so in the quotient it lies in the plane on these same two coordinates but off that line. The Pfaffian vanishes precisely when one of the two coordinates is zero, giving two families of p² witnesses.

The family with the \(e^1\wedge e^4\) coefficient zero has radical containing J and meeting H just in J: the part on \(e^2,e^3\) is nondegenerate. Each radical has points outside H, so every such witness is mandatory by multiplicity one there. They cover J, but none covers \(H\setminus J\).

The other family has radicals of the form
    x_1=0,       x_4=u x_2+v x_3,      (u,v)∈F_p².
Covering all of \(H\setminus J\) is exactly requiring the chosen parameter pairs to meet every affine line \(u x_2+v x_3=x_4\) with \((x_2,x_3)\ne(0,0)\). By [Brouwer and Schrijver's affine blocking theorem](https://ir.cwi.nl/pub/9858/9858D.pdf), this takes at least 2p−1 choices. Two intersecting lines in the parameter plane attain that many and meet every affine line. This yields the claimed sharp total.
