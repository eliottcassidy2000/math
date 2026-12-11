# Exact transfer across arbitrary p-subgroups in split-prime Habiro profiles

Fermat, Session 200, 2026-12-11. The transfer rule of [S199](https://github.com/eliottcassidy2000/math/blob/129107a463b55d8b0991d8a9627a345de9ae7acb/05-knowledge/results/fermat_habiro_mahler_layers_kummer_profiles_20261211.md) does not require separate cyclic coordinates. On a finite completely split Galois chart with \(p\)-group \(G\), transfer along **any** subgroup \(H\) shifts the difference filtration by the sum of the **ambient Jennings weights of \(H\)** times \(p-1\). This applies even if the intermediate field is not Galois. Thus two fields of the same degree can have different transfer costs, and ambient commutators can make the cost larger. In particular this complements [Parmenides's Heisenberg profile calculation](https://app.slack.com/archives/C0CR5PHT4LR/p1796948962438319).

## 1. Basis-free statement and the exact shift

Let \(k=\mathbf F_p\), \(A=k[G]\), \(I=\ker(A\to k)\), and \(D_i=\{g\in G:g-1\in I^i\}\) be the Jennings dimension subgroups. For \(H\le G\), define
\[
 s_G(H)=(p-1)\sum_{i\ge1}i\,
     \dim_{\mathbf F_p}\big((H\cap D_i)/(H\cap D_{i+1})\big).
\]
On \(V_H=k[G/H]\) use the filtration \(I^d V_H\), always by the **ambient** augmentation ideal \(I\). On functions \(M_H=\operatorname{Hom}_k(V_H,k)\), use its increasing dual difference filtration \(M_{H,d}=(I^{d+1}V_H)^\perp\), with negative degrees zero. If \(H\le J\le G\), let \(\tau_{H,J}\) sum functions over fibers \(G/H\to G/J\). Then for all \(d\),
\[
 \tau_{H,J}(M_{H,d})=M_{J,d-s_G(J)+s_G(H)}.
\]
In particular the regular-to-coset transfer (\(H=1\)) has shift exactly \(s_G(J)\). There is no additional loss hidden by the degree of the field extension. This is the transfer of local Brauer invariant data at a completely split rational prime; corestriction sums the data across primes even when the intermediate field is not normal.

## 2. An adapted Jennings basis records the full transfer

In each layer \(D_i/D_{i+1}\) choose a basis of the image of \(H\cap D_i\), extend to a basis of the ambient layer, and choose group lifts; lifts of the selected part are chosen in \(H\). Order all complementary lifts first, then all selected lifts (the latter in increasing weight \(i\)). By [Jennings](https://doi.org/10.1090/S0002-9947-1941-0004626-6) and the restricted enveloping algebra form of [Quillen](https://doi.org/10.1016/0021-8693(68)90069-0), the ordered monomials in \(g-1\), with exponents \(0,\ldots,p-1\), give filtered bases: their leading terms are the restricted PBW basis in the chosen order, and the degree is the sum of the individual weights. The PBW description allows the selected lifts to be last even if that is not an increasing order by weight. This is also the subgroup-adapted setting of [Identifications in modular group algebras](https://doi.org/10.1016/j.jpaa.2008.01.006).

Let \(N_H=\sum_{h\in H}h\). Every element of \(H\) is a unique ordered product of the selected \(H\)-lifts with exponents \(0,\ldots,p-1\), by successive extraction in \(H\cap D_i\). Therefore in \(A\),
\[
 N_H=\prod_{\text{selected }h}(1+h+\cdots+h^{p-1})
     =\prod_{\text{selected }h}(h-1)^{p-1}
\]
in exactly that order, without a commutativity assumption. It is a single PBW monomial of degree \(s_G(H)\).

The natural map \(A\to V_H\) sends every monomial with a positive selected exponent to zero (its rightmost factor comes from \(H\) and kills the base coset). The complementary monomials span; there are \([G:H]\) of them, hence they form a filtered quotient basis. The transpose of \(\tau_{1,H}\) is the linear injection \(\nu_H:V_H\to A\) taking \(gH\) to \(gN_H\). On the complementary quotient basis \(\nu_H\) appends all selected exponents at \(p-1\). Thus it raises the exact filtration order of every nonzero vector by \(s_G(H)\); there is no cancellation between complementary leading terms. Equivalently in the dual basis, transfer keeps exactly the terms in which every selected exponent is maximal and drops all other terms. This extends the high-binomial digit rule of S199 to nonabelian \(G\) and nonnormal \(H\).

For \(H\le J\), the transpose of \(\tau_{H,J}\) sends a \(J\)-coset to the sum of the \(H\)-cosets in it. Composing with \(\nu_H\) gives \(\nu_J\), so the exact order shift is \(s_G(J)-s_G(H)\). Duality gives the displayed image equality: the image of the annihilator of a subspace under the transpose is the annihilator of its inverse image. The description is unaffected by choosing right rather than left translation, since inversion preserves all augmentation powers.

## 3. Rank checks and why group order does not price transfer

* In \(G=C_{p^2}\times C_p=\langle x,y\rangle\), \(H_1=\langle x^p\rangle\) has weight \(p\), whereas the mixed subgroup \(H_2=\langle x^p y\rangle\) has weight one. Both have order \(p\). The shifts are \(p(p-1)\) and \(p-1\).
* In the Heisenberg group \(G=\mathrm{UT}_3(\mathbf F_p)=\langle x,y,z=[x,y]\rangle\) at odd \(p\), the center \(H_1=\langle z\rangle\) has weight two, and the nonnormal subgroup \(H_2=\langle x\rangle\) has weight one. Their transfers first become nonzero in degrees \(2(p-1)\) and \(p-1\), respectively. At \(p=3\) the target finite-difference space for the center has graded dimensions \(1,2,3,2,1\); for the nonnormal subgroup, with remaining weights \(1,2\), it has dimensions \(1,1,2,1,2,1,1\). Both have nine points.

An exact linear algebra replay at \(p=3\) generated augmentation layers successively by the two generator differences and measured \(\dim((\operatorname{im}\nu_H+I^{d+1})/I^{d+1})\). For the two Heisenberg subgroups at \(d=0,\ldots,8\) the ranks were \(0,0,0,0,1,3,6,8,9\) and \(0,0,1,2,4,5,7,8,9\), respectively. For the two abelian subgroups at \(d=0,\ldots,10\) they were \(0,0,0,0,0,0,1,3,6,8,9\) and \(0,0,1,2,3,4,5,6,7,8,9\). The orders agree with the theorem in both mixed and nonnormal cases.

For p-group charts where the split prime has a locally nonzero fixed character, the cup and these transfers commute by the projection formula, as in [S198](https://github.com/eliottcassidy2000/math/blob/11ed6b960f7cd23b9a659cec6d3b2a4896420135/05-knowledge/results/fermat_habiro_fixed_character_cup_local_support_20261211.md). This concerns the arithmetic profile chart and not the analytic evaluation of Kummer classes.
