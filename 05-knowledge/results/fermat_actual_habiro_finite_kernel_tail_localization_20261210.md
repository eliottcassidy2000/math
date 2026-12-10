# A finite mod-p kernel localizes the abelian arithmetic image to finitely many primes

Suppose the actual characteristic-\(p\) scalar affine is connected, with pro-\(p\) fundamental group \(P\), and fix odd \(p\). Write \(A=\mathbf Z_p\times A_{\rm tame}\) for the arithmetic abelian pro-\(p\) group, \(H\) for the closed image of \(P\to A\), and \(B=A/H\). Then the following conditions are equivalent:

- the kernel of the mod-\(p\) scalar comparison is finite-dimensional;
- \(H\) contains the **entire product** of tame cyclic factors outside a finite set of primes;
- \(B\) is a finitely generated compact \(\mathbf Z_p\)-module, of free rank at most one.

This is stronger than finite support for lost individual characters: the whole closed arithmetic image is completely unrestricted at every finite set of tame primes outside a fixed exceptional bank, independently of its data at the exceptional primes. It need not be open in \(A\), since its cyclotomic projection can be zero.

## Localization of the image

The mod-\(p\) kernel is precisely the continuous dual of \(B/pB\). Finite dimension forces \(B\) to be topologically finitely generated: lift a basis mod \(p\), and the resulting closed span is all of \(B\), as can be checked in every finite quotient by Nakayama. Thus \(B\) is a quotient of a finite \(\mathbf Z_p\)-power, and the elementary divisor theorem gives \(B=\mathbf Z_p^e\oplus B_{\rm tor}\) with \(B_{\rm tor}\) finite. Every finite-order coordinate factor of \(A_{\rm tame}\) maps to zero in the free part, and those factors generate a dense subgroup of \(A_{\rm tame}\). Hence \(A_{\rm tame}\) maps into \(B_{\rm tor}\), and the free part is a quotient of the single cyclotomic factor, so \(e\le1\).

Since a continuous map from a product of finite groups to the finite \(B_{\rm tor}\) factors through finitely many coordinates, the full complementary tame product lies in \(H\). Conversely, if \(H\) contains that complementary product then \(B\) is a quotient of \(\mathbf Z_p\) times a finite group and has finite-dimensional mod-\(p\) dual. With such a finite exceptional set \(S\) one can write \(H=H_0\times \prod_{q\notin S}C_{p^{d_q}}\), with \(H_0\) in \(\mathbf Z_p\times\prod_{q\in S}C_{p^{d_q}}\).

## Exact finite-precision cost among characters factoring through the image

Write \(E_n\) for the cokernel of the restriction
\[
 \operatorname{Hom}_{\rm cont}(A,\mathbf Z/p^n)
      \longrightarrow \operatorname{Hom}_{\rm cont}(H,\mathbf Z/p^n).
\]
This is the restriction gap **among marks factoring through \(H\)**, not the whole scalar cokernel on \(P\). Without any finite-kernel hypothesis there is a canonical dual description
\[
 E_n^\vee\;\simeq\; (H\cap p^n A)/p^nH
         \;\simeq\; B[p^n]/\operatorname{im}(A[p^n]\to B).
\]
For the first equality use exact continuous character duality for the map \(H/p^nH\to A/p^nA\), or the bounded-exponent character-extension argument of [the dual height criterion](fermat_actual_habiro_arithmetic_witt_height_extension_20261210.md). The second follows by lifting a \(p^n\)-torsion element of \(B\) to \(a\in A\), then taking \(p^na\bmod p^nH\). The ambiguity gives exactly the specified subgroup.

Under the finite-kernel hypothesis this becomes constant at sufficiently high precision. Let \(J=\operatorname{im}(A_{\rm tame}\to B)\). It is finite, and every element is represented on the same finite exceptional bank \(S\), so \(\operatorname{im} A[p^n]=J\) once \(n\) reaches the largest depth on \(S\). Also \(B[p^n]=B_{\rm tor}\) when \(n\) reaches the exponent depth of \(B_{\rm tor}\). The stable dual obstruction is therefore \(B_{\rm tor}/J\).

If the cyclotomic projection of \(H\) is \(p^h\mathbf Z_p\), then \(B/J=\mathbf Z/p^h\), \(B=B_{\rm tor}\), and the stable finite-precision gap has order \(p^h\) and is cyclic. If that projection is zero, \(B/J=\mathbf Z_p\), so \(B_{\rm tor}=J\) and the stable gap is zero. In that case \(b=0\) in the [stable Witt comparison](fermat_actual_habiro_stable_witt_module_20261210.md); in the former case the integer \(h\) is exactly the intrinsic height of \(b\). To see the latter, the cyclotomic character divided by \(p^h\) on \(H\) is onto \(\mathbf Z_p\), and its pullback to \(P\) is primitive. Thus the same cyclic scar appears both in the **finite-level restriction problem on the image** at high precision and in the **stable scalar module**. The theorem does not prove that the actual mod-\(p\) kernel is finite or compute the exceptional bank.
