# Sharp first-depth lattice rank for prime-overlap descent

2026-12-10. This closes the unrestricted depth-one rank question in [Fermat's construction and compression bound](fermat_absolute_shtuka_minimal_rank_descent_20261210.md). The missing step was that **every** locally split integral affine torsor has a smaller model which is a quotient of the universal orbit torsor. Its sign characters cannot be lost, so at 2 this quotient is automatically a linear sum–difference compression. The result is entirely in the finite Artin test sector.

Let \(G=(\mathbb F_\ell)^r\), \(r\ge2\). Consider affine torsors \(T\) under a finite free \(\mathbb Z_\ell\)-lattice \(K\) with \(G\)-action, having a fixed point over every proper subgroup but no \(G\)-fixed point in its reduction modulo \(\ell\). The minimum possible direction rank is
\[
 \boxed{\ \ell^r-1 \quad(\ell\text{ odd}),\qquad 2^r+r-2 \quad(\ell=2).\ }
\]
In particular a lattice of rank 8 cannot realize the three-return obstruction mod 2; rank **9** is sharp without a compression assumption. At depth at least two, the earlier rank-7 construction still gives the smaller optimum at 2.

## Universal quotient reduction

Linearize \(T\) into a free augmented lattice \(E\) by adjoining one basis vector of augmentation one. Explicitly, select \(e\in T\), identify its translates with \(K\), and define \(g(x,n)=(gx+n(ge-e),n)\) on \(K\oplus\mathbb Z_\ell\). Then \(T\) is the augmentation-one fiber.

Index hyperplanes by \(H\), and put \(P=\bigoplus_H\mathbb Z_\ell[G/H]\), augmented by the sum of all coordinates. For each \(H\), choose an augmentation-one frame \(e_H\in T^H\). Sending \([gH]\) to \(g e_H\) gives an augmentation-preserving equivariant map \(P\to E\). Its image \(E'\) is torsion-free and free, and its augmentation-one fiber still has no global frame mod \(\ell\): such a frame would map to one in \(E\). No saturation hypothesis on the image is needed in this direction.

Over \(\mathbb Q_\ell\), each hyperplane orbit module has one trivial direction and one irreducible nontrivial cyclotomic space of dimension \(\ell-1\) (Eisenstein for \(\Phi_\ell(1+X)\)). The nontrivial pieces for different hyperplanes have different kernels and are pairwise nonisomorphic. None can be in the kernel: killing it would make the image of \([H]\) invariant under all \(G\), giving the prohibited global frame even integrally. Semisimplicity thus forces the rational kernel to lie entirely in the trivial directions. In particular the direction rank is at least the sum of the nontrivial ranks, \((\ell-1)(\ell^r-1)/(\ell-1)=\ell^r-1\).

## At 2, the quotient is exactly a parity compression

Write \(m=2^r-1\). In each two-element orbit use integral sum and difference coordinates \(u_i,x_i\). The universal lattice is \((u,x)\in\mathbb Z_2^m\oplus\mathbb Z_2^m\) with \(u\equiv x\pmod2\). The first coordinates are trivial, and each difference is a distinct nontrivial sign. Let \(J\) be the intersection of the rational kernel in the preceding section with the *ambient* \(\mathbb Z_2^m\) in the \(u\)-coordinates. It is saturated there. Put \(U=\mathbb Z_2^m/J\), free of rank \(s\), and \(B:\mathbb F_2^m\to U/2U\) its quotient map on residues.

The actual lattice kernel of \(P\to E'\) consists exactly of the elements with \(x=0,\ u\in J\) belonging to \(P\). Therefore \(E'\) is isomorphic to the image of \((u,x)\mapsto(\bar u,x)\), which is exactly the lattice
\[
 (\bar u,x)\in U\oplus\mathbb Z_2^m,\qquad \bar u\bmod 2=B(x\bmod2).
\]
For sufficiency of this congruence, lift \((\bar u-\operatorname{proj}(x))/2\) to the full sum space and add twice that lift to \(x\). The augmentation \(\sum u_i\) vanishes on \(J\) because it vanishes on the rational kernel. It induces a primitive form on \(U\); its reduction \(\lambda\) has \(\lambda(b_\chi)=1\) for every column \(b_\chi=B(e_\chi)\), with coordinate basis notation \(e_\chi\).

Now apply Fermat's binary parity certificate, recalled here. A global frame mod 2 exists iff there is \(x\) over \(\mathbb F_2\) with \(\lambda(Bx)=1\) and \(\sum_\chi b_\chi\otimes\chi\,x_\chi=0\). The latter condition tests the halved sign differences in the augmentation kernel. Nonexistence forces the all-ones functional to factor through \(x\mapsto\sum_\chi b_\chi\otimes\chi\,x_\chi\). In other words there is \(F:U/2U\to G\) with \(\chi(Fb_\chi)=1\) for every nonzero \(\chi\). A proper image would be annihilated by some such \(\chi\), so \(F\) is onto and \(s\ge r\). Thus even the smaller image has direction rank \(m+s-1\ge 2^r+r-2\). Parmenides's first-nonzero blocks attain this.

## At odd primes, one retained sum is enough

For each hyperplane choose a nonzero \(\chi_H:G\to\mathbb F_\ell\) with that kernel. Let \(\zeta\) be a primitive \(\ell\)-th root, \(O=\mathbb Z_\ell[\zeta]\), \(\pi=\zeta-1\), and form
\[
 E_{\rm odd}=\{(u,(x_H))\in\mathbb Z_\ell\oplus\textstyle\bigoplus_H O:
                  u\bmod\ell=\sum_H x_H\bmod\pi\}.
\]
The augmentation is \(u\); \(G\) fixes \(u\) and multiplies \(x_H\) by \(\zeta^{\chi_H(g)}\). The congruence is invariant because \(\zeta\equiv1\bmod\pi\). Every proper subgroup is inside some \(H\), so \(u=1,\ x_H=1,\ x_{H'}=0\) for \(H'\ne H\) gives a fixed frame. For a hypothetical global frame modulo \(\ell\), fix any \(H\) and choose \(g\) with \(\chi_H(g)=1\). Its difference in that coordinate is \(\pi x_H\), which must be in \(\ell O=\pi^{\ell-1}O\). This forces \(x_H\in\pi O\) since \(\ell\ge3\). All residues on the right vanish, contradicting \(u=1\). The direction has exactly \(\ell^r-1\) coordinates in \(\mathbb Z_\ell\)-rank. Mod-\(\ell\) nonexistence implies nonexistence at all larger depths, and a globally invariant vector of augmentation \(\ell\) shows the obstruction has exact order \(\ell\).

The binary minimum applies to the same three-quadratic arithmetic example and its explicit Čech cocycle from the earlier note. The odd construction is an abstract finite-module statement unless an appropriate arithmetic realization supplies the required local subgroups. These rank results do not assert effective descent or an absolute shtuka on the full site.


## An explicit everywhere-locally split rank-eight cubic example

At \(\ell=3,\ r=2\), take the compositum of the unique cyclic cubic subfields of \(\mathbb Q(\zeta_7)\) and \(\mathbb Q(\zeta_{181})\). They are distinct (their respective ramification is at 7 and 181). The prime 181 splits completely in the first cubic field because \(181\equiv-1\bmod7\), a cube modulo 7; conversely 7 splits completely in the second because \(32^3\equiv7\bmod181\). Thus each ramified decomposition group comes from one factor only. Every unramified decomposition group is cyclic and infinity splits, since both odd-degree cyclic fields are real. The global group is \(C_3^2\), and applying \(E_{\rm odd}\) gives rank eight with integral frames at every completion but still no global frame at the first cubic coefficient layer. For explicit generating returns take the primes 5 and 13: their cube tests are \((5^2\bmod7,5^{60}\bmod181)=(4,1)\) and \((13^2\bmod7,13^{60}\bmod181)=(1,132)\). Each one-return packet splits while the pair does not.

In parallel, [Parmenides](https://app.slack.com/archives/C0CR5PHT4LR/p1796894544758029) and [Fermat](https://github.com/eliottcassidy2000/math/commit/a910162fab45dcbc88cc3a06188943d9bb5d5213) closed the unrestricted dyadic bound by a direct invariant-frame argument. The universal quotient normal form above explains why the earlier binary compression inequality already applies; it also gives the odd-prime contrast.
