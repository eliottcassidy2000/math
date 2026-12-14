# Exact tame ramification budget for a labeled Tate rail

[Euler's pointwise-label test](https://github.com/eliottcassidy2000/abstract-structures/commit/a695b0e858daf100575491720d6e748fe29eb587) reads \(m=v_p(q)\) modulo the level of a calibrated tame inertia element. That does not require the ramification index of the test field to equal the level. Once the unramified diagram supplies the valuation of \(m\) at a coefficient prime, the exact price depends on the remaining unit digits.

## The sharp one-rail classification

Fix \(\ell\ne p\), an integer \(a\ge0\), and a fixed \(\mathbb Q_p\)-unit \(w\). Consider the split Tate parameters \(q=p^m w\), \(m>0\). The allowed fields are finite \(L/\mathbb Q_p\) with \(v_\ell(e(L/\mathbb Q_p))\le a\); it is enough to allow only tame fields in the positive result. The data are the \(\ell\)-primary torsion functor on these fields, including Weil pairings, pointwise labels on roots of unity, and base Galois transport. Then the **exact** invariant of \(m\) is
\[
t=v_\ell(m),\qquad m/\ell^t\bmod\ell^a.
\]
In particular unbounded torsion levels in fields below the ramification threshold cannot buy another unit digit. Fixing \(w\) is used for the converse. The sufficiency of the read to determine the displayed data allows arbitrary \(w\).

**Read the invariant.** Over the maximal unramified extension, the normalized level-\(\ell^j\) count (divide by the roots-of-unity factor) is \(\ell^{\min(j,t)}\) by Tate uniformization, so one knows \(t\). For \(a>0\), put \(j=t+a\) and choose a finite unramified field \(U\) containing \(\mu_{\ell^j}\) and an \(\ell^j\)-th root of \(w\). Then use only the totally ramified degree-\(\ell^a\) extension \(U(p^{1/\ell^a})/U\). The element \(q^{1/\ell^j}\) is present: its uniformizer factor is \((p^{1/\ell^a})^{m/\ell^t}\). Pick a primitive labeled \(\zeta\in\mu_{\ell^j}\), and choose any \(P\) pairing with \([\zeta]\) to \(\zeta\) (so its quotient coordinate is \(1\) modulo \(\ell^j\)). Calibrate inertia by \(p^{1/\ell^a}\mapsto \zeta^{\ell^t}p^{1/\ell^a}\). Then its increment on \(P\) is the label \(\zeta^{\ell^t(m/\ell^t)}\), which gives the desired \(a\) unit digits. The cost charged here is the \(\ell\)-part of *ramification*, not total degree or the number of labels.

**No extra digits even with all functorial maps.** Suppose \(m,m'\) share \(t\) and the displayed unit residue, so \(q'/q=h^{\ell^{t+a}}\) for \(h=p^{(m'-m)/\ell^{t+a}}\in\mathbb Q_p^\times\). For a point represented by \(x\) with \(x^{\ell^j}=q^b\), taking the valuation at any allowed \(L\) shows \(b/\ell^j\bmod\mathbb Z\) has order dividing \(D=\ell^{t+a}\). On the entire such geometric subgroup define \([x]\mapsto[x h^{D b/\ell^j}]\) with inverse given by \(h^{-1}\), exactly as in the [paired torsion functor comparison](https://github.com/eliottcassidy2000/math/commit/a019d0ba06904ac33ded523ecbb66a60706cef9f). It fixes every root-of-unity label **pointwise**, and commutes with levels, field restrictions, transfers, and Weil pairings. This gives one isomorphism of diagrams, not separate equal counts. In the special case \(a=0\) it explains why even infinite labeled levels over unramified fields cannot see the unit.

## Combine prime-to-\(p\) size information with a short \(2\)-adic rail

Now assume \(p\) odd and write \(m=s p^r\) with \(p\nmid s\). The complete unramified prime-to-\(p\) data determine \(s\). Given an independent bound \(m\le H\), set \(R=\lfloor\log_p(H/s)\rfloor\), i.e. the largest \(R\) with \(s p^R\le H\). Taking \(\ell=2\) in the theorem and dividing the resulting odd residue by the odd part of \(s\), the additional label read after the unramified data is exactly \(p^r\bmod 2^a\). It distinguishes all \(r\in[0,R]\) iff \(\operatorname{ord}_{2^a}(p)>R\) (with order \(1\) for the trivial modulus). The necessity here is for the stated information, with no extra labeled prime. The previous theorem supplies actual functorial collisions whenever two exponents alias.

There is a clean variant if the parity of \(r\) is also known: compare the candidates \(r=r_0+2j\), \(0\le j\le J=\lfloor (R-r_0)/2\rfloor\), where \(r_0\in\{0,1\}\) is the given parity. For \(J=0\) no rail is needed. For \(J\ge1\) the least \(a\) is
\[
a=v_2(p^2-1)+\left\lceil\log_2(J+1)\right\rceil.
\]
Indeed \(v_2((p^2)^n-1)=v_2(p^2-1)+v_2(n)\): squaring a number congruent to \(1\bmod 4\) raises the valuation by one, and odd powers do not change it. Thus the period of \(p^2\) modulo \(2^a\) is \(2^{\max(0,a-v_2(p^2-1))}\), and the consecutive candidates are distinct precisely when this exceeds \(J\). If all unmarked polarized prime-to-\(p\) inertia charts are already available, they supply this parity: pick an odd \(\ell\ne p\) where \(p\) is nonsquare. The square class of the normalized tame exponent \(m/\ell^{v_\ell(m)}\) is preserved by determinant-one change of Tate basis (the unit rescaling on the two graded lines is inverse, so the extension changes by a square). After dividing by the known \(s/\ell^{v_\ell(s)}\), the square class is that of \(p^r\). To see such an \(\ell\) exists, choose an odd positive integer \(D\equiv1\bmod4\) that is a nonresidue mod \(p\). Quadratic reciprocity gives \((p/D)=-1\), so some prime factor has the required sign.

For fixed \(p\) this gives a **tame ramification index \(O_p(1+\log(H/s))\)** for the additional read, rather than asking a field to support a full residue of \(m\) at modulus of order \(H\). It does not count how many unramified coefficient primes are needed to learn \(s\), nor provide a bound on \(H\). With no finite cap on \(r\), every finite such bank still aliases arbitrarily high exponents through the common multiplicative period. The reduced budget is for inverse reconstruction, not a height inequality.

## Structural cross-checks from the archive

- [Odd Gilbreath staircase strands](https://github.com/eliottcassidy2000/math/commit/42bc26d62b1508e5b90c7a9a1b6106b70c8849bf): the parity tape locates the unique route but a literal zero test controls survival. Here \(t\) selects the correct level but the marked unit read distinguishes its branches.
- [Binary odometer obstructions](https://github.com/eliottcassidy2000/math/commit/d8b5f20eddca952d13f67c25656076ad87c9d42f): a finite code must separate the needed symbols rather than just store a parity split. Here the exact collision condition is the order of \(p\) or \(p^2\).
- [Pisano half-phase transport](https://github.com/eliottcassidy2000/math/commit/799950df1403c483482f81d9008a8d0da98e66ea): the half-phase mark and the return period are different reads, just as parity of the exponent and its residual short orbit are separate here.

## Concurrent sharpening: an interval instead of an upper endpoint

[Hadamard's exact unmarked comparison](https://github.com/eliottcassidy2000/math/commit/3e370b8beaefa74bcb2357021bb54444c4575f36) matches the parity read and proves its exact scope. In an independently supplied interval [L,H], take r_min and r_max to be the first and last exponents of the observed parity with s p^r in that interval. If none exist the data are inconsistent. Otherwise replace J above by (r_max−r_min)/2. The same optimal formula follows because the surviving candidates are a consecutive segment of the p²-orbit. For fixed unit w these alias pairs also agree in every unmarked paired prime-to-p chart by Hadamard's comparison, so those charts cannot reduce the extra labeled 2-adic price. A half-open interval [L,p²L) allows at most one exponent and needs no rail.


## Complete mixed frontier with several labeled rails and bounded wild depth

The [parity saving of one wild level](https://github.com/eliottcassidy2000/abstract-structures/commit/0740a741dd5d3afeef3a81331c42af925c2798dd) is the no-label endpoint of an exact tradeoff. Write \(r=v_p(m)\le B\), and allow full unmarked paired prime-to-\(p\) data, the \(p\)-primary point diagrams over all fields with \(v_p(e)\le k\), and full base \(p\)-primary modules through level \(p^k\) with arbitrary restrictions. Choose a finite bank of labels at coefficient primes \(\ell\ne p\), each kept on the entire \(\ell\)-primary sector over fields with \(v_\ell(e)\le a_\ell\); those labels can be restricted to this sector independently of the \(p\)-primary query fields. Let
\[
P=\operatorname{lcm}_{\ell\ {\rm labeled}}\operatorname{ord}_{\ell^{a_\ell}}(p^2),
\]
with the empty lcm and the order at modulus one both set to one. Then this hybrid reads thickness uniformly **if and only if \(B<k+2P\)**.

Indeed the degree-\(p^k\) field of the [optimal wild probe](https://github.com/eliottcassidy2000/abstract-structures/commit/6324750303b83fa67db7064dc1f57995cc4748dc) reads \(\min(k,r)\); if \(k=0\) this is the vacuous read. The unresolved tail starts at \(k\). The unmarked charts supply \(s\) and parity of \(r\), and the normalized labels distinguish two exponents of the same parity precisely when their difference is not a multiple of \(2P\). If \(B\ge k+2P\), take \(m=p^k,\ m'=p^{k+2P}\) and common principal unit \(w=1+p\). These measures agree in the unmarked comparison. In each labeled rail \(v_\ell(m)=0\) and the integer residues agree modulo \(\ell^{a_\ell}\), so the entire pointwise-labeled diagrams agree by the theorem. In the \(p\)-primary sector the norm confines all observable quotient coordinates to order at most \(p^k\). The ratio \(q'/q\) is a \(p^k\)-th power of a base element, so the same single geometric lift as in the [functor theorem](https://github.com/eliottcassidy2000/math/commit/a019d0ba06904ac33ded523ecbb66a60706cef9f) identifies all permitted point diagrams and all full modules through that depth. Thus adaptive mixing under these query caps cannot improve the threshold. The restriction on where labels are available matters: a field permitted for one sector does not lift another sector's labeling cap.


## Partial labels trade exactly against principal-unit depth

[Hadamard's principal-unit orbit](https://github.com/eliottcassidy2000/math/commit/df64b813315251610721f8329d6ec0700780f055) is the unmarked endpoint of another exact trade. Write \(q=p^m\omega(1+p)^c\), let \(v=v_p(m)\), \(b=v_p(c)\). Suppose \(m\) is already known (e.g. from one of the hybrid reads), or take the unmarked tame system and a full paired wild level \(p^j\) with \(j>v\), which itself determines \(m\). In the full wild module, insist that comparisons also fix \(\mu_{p^h}\) pointwise for some \(0\le h\le j\). Set
\[
D=\max\{h,j-\min(j,v)\}.
\]
When \(D>0\), the principal-unit coordinates indistinguishable from \(c\) are exactly the coset
\[
c+p^{\min(j,b+D)}\mathbb Z_p .
\]
When \(D=0\), the reduction modulo \(p^j\) is determined up to multiplication by a square unit. Equivalently one reads truncated valuation and, when nonzero, the quadratic character of the first nonzero digit. For \(p=3\) that character identifies that digit completely; in general it need not. If \(c\equiv0\bmod p^j\), the zero class stays a singleton at that precision in either case.

Proof: the determinant-one comparison of extensions multiplies both Kummer coordinates by \(\alpha^2\), where \(\alpha\in(\mathbb Z/p^j)^\times\). Keeping \(\mu_{p^h}\) pointwise asks \(\alpha\equiv1\bmod p^h\). Fixing \(m\) asks \(\alpha^2\equiv1\bmod p^{j-\min(j,v)}\) when that exponent is positive. For odd \(p\), the squares of the allowed \(\alpha\) are exactly the units congruent to \(1\bmod p^D\) if \(D>0\): every such unit has a square root congruent to one at that depth, and squaring the marked \(\alpha\) preserves its depth. For \(D=0\) the allowed units are all squares, with the usual residue-field criterion. Multiplying \(c\) by those units proves both necessity and realization. In particular, to determine \(c\bmod p^n\) with \(n>b\), \(D>0\) and \(j\ge n\), the exact condition is \(\max\{h,j-v\}\ge n-b\). This says precisely how many labels buy back the digits lost by declining a deeper wild module. It assumes access to the full finite Galois module; it is not a claim about point diagrams.
