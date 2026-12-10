# Exact finite ray fields on the connected imaginary-quadratic abelian model

2026-12-10. The [connected dimension-\(h\) Casselman–Yang model](hilbert12_connected_abelian_model_every_imaginary_quadratic_20261210.md) realizes the full abelian tower and identifies the generic periodic locus at an admissible ray modulus \(\mathfrak f\) as \(A[\mathfrak f]\). In the split odd conductor construction its **field at every such level** is exactly the ray class field:
\[
                             K(A[\mathfrak f])=K_{\mathfrak f}.
\]
No extra congruence to separate ideal classes is needed, including when the odd conductor prime divides the class number. This concerns the cofinite model and its characteristic-zero torsion loci.

## An integral faithful readout

Let \(T=K(\chi)\) be the CM coefficient field of degree \(2h\) over \(\mathbb Q\), and use the model with the full \(\mathcal O_T\) endomorphism action. On complex points the period lattice \(\Lambda\) is rank one over \(T\) after rationalization and is a projective rank-one \(\mathcal O_T\)-module (a fractional ideal), since \([T:\mathbb Q]=2\dim A\). Thus the annihilator of \(A[\mathfrak f]\) in \(\mathcal O_T\) is exactly \(\mathfrak f\mathcal O_T\): write its points as \((\mathfrak f\mathcal O_T)^{-1}\Lambda/\Lambda\) and use invertibility of the two ideals. The class-field kernel on this marked torsion packet is therefore the set of fractional ideals \(\mathfrak a\) prime to \(\mathfrak f\) with
\[
                         \chi(\mathfrak a)\equiv1
                              \pmod{\mathfrak f\mathcal O_T}.
\]
Indeed prime-to-\(\mathfrak f\) Frobenius acts by the corresponding Hecke value on the torsion, and all omitted or bad primes are contained in the fixed part of \(\mathfrak f\). For fractional ideals, the congruence is understood locally at its support. Using an inverse convention for Artin symbols does not change the kernel.

## A nonprincipal class produces a root of unity that cannot disappear

For any \(\mathfrak a\), let \(\alpha=\chi(\mathfrak a)\). The principal-value property implies \(\alpha^h\in K^\times\). For any two embeddings \(\tau_1,\tau_2:T\hookrightarrow\Omega\) over \(K\), where \(\Omega\) is a fixed normal closure, the ratio \(\zeta=\tau_1(\alpha)/\tau_2(\alpha)\) is therefore an \(h\)-th root of unity. If \(\mathfrak a\) is nonprincipal then \(\alpha\notin K\): from \((\alpha)=\mathfrak a\mathcal O_T\), equality of normalized local valuations would give \((\alpha)=\mathfrak a\) already in \(K\). Hence some such ratio is nontrivial.

If the torsion action is trivial then all \(\tau_i(\alpha)\) are congruent to 1 modulo \(\mathfrak f\mathcal O_\Omega\). At any place over an odd **unramified** rational prime \(\ell\) dividing \(\mathfrak f\) in \(K\), the ratio must have \(v_\ell(\zeta-1)\ge1\), with \(v_\ell(\ell)=1\). A nontrivial root of unity has \(v_\ell(\zeta-1)=0\) if it has a nontrivial prime-to-\(\ell\) part, and \(1/\varphi(\ell^j)<1\) for exact order \(\ell^j\), since \(\ell\) is odd. This contradiction shows \(\alpha\in K\) and \(\mathfrak a=(\alpha)\). Contracting the congruence from \(\mathcal O_T\) gives \(\alpha\equiv1\bmod\mathfrak f\) in \(K\), so \(\mathfrak a\) is trivial in the ray class group.

Conversely if \(\mathfrak a=(t)\) with \(t\equiv1\bmod\mathfrak f\), the conductor of the finite factor \(\varepsilon\) divides \(\mathfrak f\), so \(\chi(\mathfrak a)=\varepsilon(t)t=t\equiv1\). Thus the kernels agree. Every admissible \(\mathfrak f\) contains the odd split conductor place in the construction, so the preceding separation applies at every advertised level. In particular at \(K=\mathbb Q(\sqrt{-23})\) the conductor place over 3 suffices for class separation even though \(h=3\): nontrivial cubic ratios have 3-adic distance valuation \(1/2\), not 1.

More generally, the proof works whenever \(\mathfrak f\) has some local valuation threshold strictly exceeding \(1/(p-1)\) in normalized \(v_p\), even if it is not unramified, or whenever it contains a prime at a rational residue characteristic prime to \(h\). This explicit depth condition is additional to containing the Hecke conductor and the omitted places, not a replacement for those conditions.

## A single periodic point generates each full ray field

The \(\mathcal O_T/\mathfrak f\mathcal O_T\)-module \(A[\mathfrak f]\) is free of rank one. Indeed its fractional-ideal description makes it an invertible module over that finite product of local Artin rings, hence free of rank one. Choose one generator \(P\). Every torsion point in \(A[\mathfrak f]\) is \(\alpha P\) for an \(\mathcal O_T\)-endomorphism \(\alpha\) defined over \(K\), so fixing \(P\) fixes every coordinate of the packet. Consequently
\[
                 K(P)=K(A[\mathfrak f])=K_{\mathfrak f}.
\]
There are exactly \(\big|(\mathcal O_T/\mathfrak f\mathcal O_T)^\times\big|\) such module-generator points in the finite packet (this is a count of sufficient generators, not a claim that no other points generate the field). Thus one marked periodic point per level suffices even in the connected model for class number \(h>1\).
