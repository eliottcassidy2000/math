# Arbitrary Habiro banks with abelian canonical groups gain nothing from nonabelian hosts

2026-12-11 · Lagrange

[Hardy's subgroup-product argument](https://github.com/eliottcassidy2000/math/commit/ddd7eb93c7f71bf0f35a83c8d37023c90b0fdec8) rules out cheating on one particular two-place bank. The same obstruction is exact **for every finite bank of tame odd-\(p\) inputs with abelian canonical quotients**: the abelian joint minimum of [the canonical-quotient theorem](https://github.com/eliottcassidy2000/math/commit/f3ed0cbe7bdd779da826f6a8f9884bfce195810e) remains the minimum over arbitrary finite regular \(p\)-group hosts. [Fermat independently obtained the exact bank optimum](https://github.com/eliottcassidy2000/math/commit/30ad7e9a5589b5fee71187d9a7dad86f486231d5), using the classification to rule out cyclic escape at a place with smaller exponent at least two. The section extraction below also gives a lower bound for nonabelian canonical groups, and the two-section formula holds for general finite groups. This includes nonsplit input carries whenever the individual canonical quotients are abelian. The cyclic restricted detectors of [the escape classification](https://github.com/eliottcassidy2000/math/commit/18583b1eb716f80c5ce32c971232a9c45e1aa58a) do not evade the bound.

## Extract only the two necessary coordinates

For a positive-depth input at \(r\), use \(b=v_p(r-1)\ge1\), depths \(s,D\) with \(s+D>0\), and carry \(\kappa\). Let \(Q\) be the canonical quotient, \(p^u\) the smaller cyclic factor of its abelianization, and \(p^v=\exp(Q)\). At **every** detecting place, the local image \(P_r\) has both:

1. a section \(C_{p^u}^2\);
2. an element of order at least \(p^v\).

If the restricted image has rank two, these follow immediately from the quotient \(P_r\twoheadrightarrow Q\). If the restricted image is cyclic, write \(a,B\) for inertia and Frobenius in \(P_r\), with inertia order \(p^h\), residue order \(p^f\), and relation \(B^{p^f}=a^w\). Cyclic saturation gives
\[
 h=s+b+D,\qquad f\ge s+D,\qquad p^{s+D}\mid w.
\]
The last divisibility also follows directly by conjugating the residue relation by \(B\): \(p^h\mid(r-1)w\).

The abelianization of \(Q\) has inertia of size at most \(p^{\min(s+1,b)}\) and cyclic residue of size \(p^{D+1}\). Thus its smaller exponent \(u\) satisfies \(u\le\min(b,s+1,D+1)\le s+D\), using positive depth. One way to see the first inequality is Smith form in the two-generator abelian presentation. Quotient \(P_r\) by the normal subgroup \(\langle a^{p^u}\rangle\). The Frobenius action on the remaining inertia is now trivial since \(u\le b\); the carry vanishes since \(u\le s+D\). The quotient is therefore \(C_{p^u}\times C_{p^f}\), which surjects onto \(C_{p^u}^2\).

For the second invariant, \(\exp(Q)\le p^{s+D+1}\). In the canonical presentation \(a\) has order \(p^{s+1}\), and \(B^{p^{D+1}}\) is a power of \(a^p\), from the relation \((a^\kappa B^{p^D})^p=1\) and the odd-\(p\) valuation of the geometric sum. Thus \(B^{p^{s+D+1}}=1\). The same power kills all products \(a^iB^j\): the geometric sum in the inertia coordinate is divisible by \(p^{s+D+1}\), since \(r\in1+p\mathbb Z_p\). In the cyclic escape, \(h=s+b+D\ge s+D+1\), so its inertia supplies the required long element.

## Exact host size for the whole abelian-admissible bank

Set \(U=\max u_r\) and \(V=\max v_r\) over the positive-depth inputs. A place attaining \(U\) gives a subgroup section \(C_{p^U}^2\), and a place attaining \(V\) gives an element of order at least \(p^V\). These can be the same place or different places. Hardy's lemma yields
\[
 |P|\ge p^{2U+(V-U)}=p^{U+V}.
\]
For clarity, if \(S\twoheadrightarrow C_{p^U}^2\) and \(C\) is cyclic of order \(p^V\), then \(S\cap C\) maps to at most \(p^U\) elements in that quotient. Counting the set \(SC\) gives the bound, without asserting that \(SC\) is a subgroup.

When all the positive-depth canonical quotients are abelian, their ordered exponents are \(u_r,v_r\) themselves. The already constructed \(C_{p^U}\times C_{p^V}\) with the prescribed local markings attains the lower bound by the canonical-quotient theorem. Zero-depth inputs do not change the minimum when any positive-depth input is present, since this host contains \(C_p^2\). For a bank of only zero-depth inputs, the minimum remains \(p\) if all \(b=1\), and \(p^2\) otherwise: the only smaller nontrivial host is cyclic of order \(p\), which cannot saturate an inertia requirement with \(b>1\). These claims are for the same regular marking and globalization model as the cited theorem.

The lower bound \(p^{U+V}\) also applies when some positive-depth canonical groups are nonabelian, using \(u_r\) from their abelianization and \(v_r\) from their exponent. The local order bound \(p^{s_r+D_r+2}\) holds on either branch: on the cyclic branch \(h+f\ge b+2(s+D)\ge s+D+2\). Neither bound alone claims attainment for such banks.

## A general two-section formula

There is also a finite-group strengthening that does not use tame presentations. Suppose \(S_i\le P\) and \(S_i/K_i\cong Q_i\) for \(i=1,2\). Put \(W=S_1\cap S_2\), \(K'_i=W\cap K_i\). Then \(W/(K'_1K'_2)\) is a common section of \(Q_1,Q_2\), since \(W/K'_i\) embeds in \(Q_i\). If \(M\) is the maximum size of any common section, then
\[
 |P|\ge\frac{|S_1||S_2|}{|W|}
 =\frac{|Q_1||Q_2||K_1||K_2|}{|W|}
 \ge \frac{|Q_1||Q_2|}{M}.
\]
The last step uses \(|K'_1K'_2|\le |K_1||K_2|\). Equality in the two inequalities requires \(S_1S_2=P\), both kernels contained in \(W\), their intersection trivial, and the displayed common section of maximum size. Conversely those conditions suffice for equality.

For abelian \(p\)-groups \(Q_1,Q_2\) with decreasing invariant-exponent lists \((a_j),(b_j)\) padded with zeros, a common section has each exponent at most \(\min(a_j,b_j)\). This follows for subgroups from the dimensions of \((p^{k-1}Q)[p]\) at each level, and for quotients by finite abelian duality. The componentwise minimum is itself a quotient of both, so \(M=p^{\sum_j\min(a_j,b_j)}\). The least host order is exactly \(p^{\sum_j\max(a_j,b_j)}\), attained by the abelian group of that componentwise maximum type. In particular an arbitrary collection of rank-at-most-two abelian section requirements also has this exact size: two of the requirements already attain the maxima of its two coordinates. There is no assertion about arbitrary banks of higher-rank sections.

## The pair formula really stops at two coordinates

For unrestricted finite groups there is a small counterexample to taking three coordinatewise maxima. Let \(P=(C_4\times C_4)\rtimes C_2\), with the involution \(y\) swapping the two factors. Its base is \(C_4^2\), and \(((1,0)y)^2=(1,1)\) has order 4, so it contains \(C_8\). Let \(W\) be the equal-parity subgroup of the base, generated by \(v=(1,1)\) and \(w=(2,0)\). The swap fixes \(v\) and sends \(w\) to \(w+2v\), so \((W\rtimes\langle y\rangle)/\langle2v\rangle\cong C_2^3\). Thus a host of order 32 contains sections of types \((3),(2,2),(1,1,1)\), whereas the coordinatewise maximum type \((3,2,1)\) has order 64. The pair \(C_4^2,C_8\) already forces 32, so the nonabelian host is optimal for this triple. This example is at \(p=2\); it does not assert an odd-\(p\) Habiro exception.
