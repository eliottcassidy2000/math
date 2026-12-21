# A uniform sixth-center height bound for general tall rotation

In the minimal-field perfect-rotation family, let p≥5, s=e−1≥2, and T>3s. Then the sixth ordinary rung contains a central cyclic subgroup of exact order p^(T−3s). This extends the [s=2 inverse-seam bound](shannon-tall-e3-sixth-center-intrinsic-height.md) to arbitrary defect; it does not require splitting off a fifth-rung carry or understanding the action on its short shears.

Write H=Aut⁵G, A=(H_ab)_p, Z=Z(H), and i:Z→A. Set L=T−2s. The [full integral fifth seam](automorphism-tower-perfect-rotation-fifth-full-seam.md) says Z=C_(p^L)×C_p³, and that the long component embeds into the long cyclic target of A by multiplication by p^(s−1). All other target components have exponent at most p^s. The short part of Z has exponent p; it may have a nonzero read when s=2, which does not affect the argument. Thus
```
p^s A ⊂ i(Z),     p^(s−1) ker i=0.
```
These two inclusions allow a well-defined homomorphism h:A→Z: lift p^s x through i, then multiply the lift by p^(s−1). Since only canonical maps and a killed choice are involved, h is equivariant under all automorphisms of H. Its image is p^s times the long center, of order p^(L−s). Also hi=p^(2s−1)·id on Z, by choosing the lift p^s z for input i(z).

The correction β(g)=g h([g]) fixes H/Z and is invertible on Z (its scalar there is 1+p^(2s−1)); thus it is an automorphism. It commutes with every automorphism of H by equivariance. Its n-th iterate uses the correction
```
h_n = (1 + u + ... + u^(n−1)) h,   u=1+p^(2s−1).
```
The geometric-sum valuation at odd p is v_p(n), so β has exact order p^(L−s)=p^(T−3s), as claimed. The central order bound alone cannot resolve whether the full sixth center is cyclic or whether more than one register survives. At T=3s the method gives a zero receipt even though the long determinant read has just become visible; visibility and a nontrivial equivariant return are different tests.
