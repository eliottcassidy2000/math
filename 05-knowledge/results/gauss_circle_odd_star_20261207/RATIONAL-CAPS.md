# Exact rational caps: the boundary remembers a modular square root

December 7, 2026. This is a geometric complement to the [checkerboard reduction](ODD-TWIST.md) and [spectral resonance analysis](RESONANCE.md). It gives an exact physical boundary decomposition on a positive angular fraction, not a Hardy upper bound.

## 1. One cap is one lattice row, with two separately marked ends

Take a primitive integral normal \(v=(a,b)\), \(m=a^2+b^2\), \(q=\sqrt m\). Inside the disk \(B_R\), take the half-open outer cap
\[
 R-1/q< v\cdot x/q\le R .
\]
This keeps exactly the row \(v\cdot x=k=\lfloor qR\rfloor\) of the lattice (for \(R\) large enough that the cap lies on the positive side). Choose an integral \(w\) with \(v\cdot w=1\), and set \(\mu=w\cdot(-b,a)\bmod m\). Then
\[
 \mu^2\equiv-1\bmod m,\qquad
 U=\frac{\sqrt{R^2-k^2/m}}q,\qquad
 C_v(R)=\left\lfloor U-\frac{k\mu}{m}\right\rfloor+
         \left\lfloor U+\frac{k\mu}{m}\right\rfloor+1.
\]
Indeed the lattice row consists of \(kw+j(-b,a)\), \(j\in\mathbb Z\). Dotting with the unit tangent, its coordinate divided by \(q\) is \(j+k\mu/m\). The cap interval becomes \([-U,U]\) in that coordinate. The norm congruence follows from the sum-of-two-squares identity for the dot and cross products of \(v,w\). Changing \(w\) adds a multiple of \(m\) to \(\mu\), leaving the count invariant. Direct enumeration checks the formula on 224 coprime small normals and integer radii.

All normals of a given \(m\) have the same radial parameter \(\{qR\}\), but not in general the same endpoints. For \(m>1\), \(a\) is invertible modulo \(m\) and \(\mu\equiv-b/a\bmod m\). Primitive normals of squared length \(m\) modulo quarter turns are in bijection with the roots of \(-1\) mod \(m\): associate the Gaussian ideal \((a+ib)\) with the kernel of \(i\mapsto-\mu\) into \(\mathbb Z/m\). Both have index \(m\) and one contains the other. Conversely the kernel has a generator because \(\mathbb Z[i]\) is norm-Euclidean. Its norm is \(m\); it is primitive because the kernel contains \(i+\mu\). Changing its generator by a unit produces precisely the quarter-turn orbit. Thus summing the two floor corrections at a fixed norm is a finite sawtooth test of **all** those roots, after multiplying them by the actual moving index \(k\).

At \(k\) a multiple of \(m\), those end marks coincide; if \(\gcd(k,m)>1\) they are read at a smaller modulus. This is why equidistribution of the bare fractions \(\mu/m\) across moduli does not suffice. Compare [Duke–Friedlander–Iwaniec on prime moduli](https://annals.math.princeton.edu/1995/141-2/p08) and [Kowalski–Soundararajan on CRT-root equidistribution](https://people.math.ethz.ch/~kowalski/crt-sets.pdf). A useful estimate here would need the coupled frequencies \(k=\lfloor R\sqrt m\rfloor\) and the short-test endpoints \(U\), not a fixed-frequency marginal.

## 2. The geometric leading term and a synchronized Pythagorean subset

Expansion at the tangent gives
\[
 C_v(R)-\operatorname{area}(\text{cap})
 =\frac{2\sqrt{2R}}{q^{3/2}}
       \bigl(\sqrt{\{qR\}}-2/3\bigr)
       +O\bigl(1+R^{-1/2}q^{-5/2}\bigr).
\]
The count's main term is \(2U\); the area is \(\int_0^{1/q}2\sqrt{2Rs-s^2}\,ds\). The \(\sqrt{\{qR\}}\) has mean \(2/3\) in a uniform phase. This corrects the approximation before deciding whether the two endpoints cancel.

There is an exact synchronization on the primitive Pythagorean normals, for which \(q\) is an integer. At integral \(R\), \(k=qR\) and the row is tangent: it contains a disk lattice point iff \(q\mid R\) (the point is \(Rv/q\), and \(v\) is primitive). Thus each Pythagorean cap has a negative leading discrepancy at the *same* radii; no random-angle model can declare these phases independent. For \(q\le Q\) the number of those normals is \(O(Q)\) by Euclid's parametrization, so their weights \(q^{-3/2}\) sum to a finite positive constant. For instance use \(Q=R^{1/5}\): distinct primitive directions have angular separation at least a constant times \(Q^{-2}\), and each cap has angular width \(O(R^{-1/2})\). The caps are disjoint for large \(R\). At integer radii this synchronized cap union has discrepancy
\[
 -\frac{4\sqrt{2R}}3\!\sum_{v\ {\rm primitive}:\sqrt{a^2+b^2}\in\mathbb Z}\!q^{-3/2}
 +o(\sqrt R),
\]
where the sum is over oriented normals and is nonzero even if the four axes are omitted. The estimate is for that union only. The rest of the disk can compensate for it; this is not a new global omega result.

## 3. How many caps can be used at once?

Restrict \(Q\le q\le2Q\). Distinct nearby normal directions differ by \(\Omega(Q^{-2})\) because their integer determinant is nonzero, while each cap has angular width \(\asymp(RQ)^{-1/2}\) at the outer rim (and fits into that polar sector). For \(Q=cR^{1/3}\) with small absolute \(c>0\), they are still all pairwise disjoint. There are \(\asymp Q^2\) such primitive normals, by the elementary visible-point estimate; their cap union consequently covers a positive fraction of the circumference in angular projection, of size \(\asymp Q^{3/2}/\sqrt R\). For any much smaller \(Q=o(R^{1/3})\), the same angular upper bound summed over norm dyadic ranges gives only \(o(1)\) coverage.

At the critical scale there are about \(R^{2/3}\) physical rows, so throwing away \(O(1)\) from each endpoint already exceeds the Hardy scale. Both the leading phase \(\{R\sqrt m\}\) and the modular end term must stay live. This geometric route reaches a concrete remaining test: bound their signed combination, and patch the complementary parts of the boundary, without treating the moving modular roots as uniform by fiat. It is the same lesson as the prior [Pell phase atlas](../catalan_gauss_pell_phase_atlas_20261207/README.md): a finite-field rotation and a sharp integer landing are separate observations.
