# Marked Tate comparisons: primitive transport, median gluing, and the exact excess

2026-12-12. This extends the [elliptic comparison packet](https://github.com/eliottcassidy2000/math/commit/7033093e) and the [marked Legendre height tests](https://github.com/eliottcassidy2000/math/commit/711d2d7caee29f9329ab0daddda4040b9176c8f8). The setting is one split multiplicative place, not a global shtuka.

## Primitive integral comparison

Fix \(q\) of strictly positive valuation in a finite extension \(K/\mathbb Q_p\), and write \(E_a=\operatorname{Tate}(q^a)\) for \(a\in\mathbb Z_{>0}\). For \(g=\gcd(a,b)\) the power map \(x\mapsto x^{b/g}\) induces an isogeny \(\phi_{ab}:E_a\longrightarrow E_b\). In the same marked Kummer frames, using compatible roots of \(q\), its Tate-module matrix is
\[
 M_{ab}=\operatorname{diag}(b/g,a/g).
\]
It **generates every integral Galois intertwiner** \(T_\ell(E_a)\to T_\ell(E_b)\) as a \(\mathbb Z_\ell\)-module, for every prime \(\ell\), including \(p\). Its positive degree is \(ab/g^2\), its pairing scales by that degree, and the defect group at \(\ell\) is cyclic of order \(\ell^{|v_\ell(a)-v_\ell(b)|}\).

Proof: [Tate uniformization and the Kummer description](https://www.ms.u-tokyo.ac.jp/~mieda/pdf/p-adic-uniformization.pdf) give the extension of \(\mathbb Z_\ell\) by \(\mathbb Z_\ell(1)\) with class \(a[q]\). The rational extension is nonsplit since the valuation of \([q]\) is nonzero. The cyclotomic and trivial characters on \(G_K\) differ, and consequently the indicated line is the unique stable rational line. A morphism must respect this line and its saturated lattice. If its diagonal scalars are \(u,w\), naturality of extensions gives \(ua[q]=wb[q]\), hence \(ua=wb\). Equivalently \((u,w)=z(b/g,a/g)\) with \(z\in\mathbb Z_\ell\), since at least one of \(a/g,b/g\) is a unit. Subtracting \(zM_{ab}\) would give a morphism from the trivial quotient to the cyclotomic line; there is none. Finally the power map multiplies the root-of-unity basis by \(b/g\), and the compatible root of \(q^a\) goes to \((q^{b/\ell^n})^{a/g}\), giving the displayed second entry. Its kernel has cardinality \((a/g)(b/g)\) by counting roots in the preimage of the target lattice modulo the source lattice, and the pairing multiplier is the determinant. In particular an arbitrary matrix cannot use an off-diagonal entry to bypass the integral cost.

## Three boundaries and repeated-prime excess

For \(a,b,c>0\), compare by \(b\) instead of directly:
\[
 M_{bc}M_{ab}=e(a,b,c)M_{ac},\qquad
 e(a,b,c)=\frac{b\gcd(a,c)}{\gcd(a,b)\gcd(b,c)} .
\]
Primewise, \(v_\ell(e)\) is the distance from \(v_\ell(b)\) to the closed interval between \(v_\ell(a)\) and \(v_\ell(c)\). Thus optimal transports compose optimally precisely when the middle mark is coordinatewise between the extremes. For any path the same result reads
\[
 2v_\ell(e)=\sum_i |v_\ell(a_{i+1})-v_\ell(a_i)|-|v_\ell(a_k)-v_\ell(a_0)|.
\]
The actual Smith exponents of the composite are \(v_\ell(e)\) and \(v_\ell(e)+|v_\ell(a_k)-v_\ell(a_0)|\). The proof is multiplication of the displayed diagonal matrices, or total positive and negative variation along the integer exponent path. Composition remains bracket-independent even when \(e>1\). Distinct one-prime steps along a monotone path give the commuting adjacent-swap hexagon; a prime step followed by its reverse gives \([\ell]\) on both coordinates. The difference is already visible for \(2\to3\to6\), which incurs \([2]\), versus \(2\to4\to8\), which incurs no excess.

The exact height for this fixed frame is \(d(a,b)=\log\deg(\phi_{ab})=\sum_\ell |v_\ell(a)-v_\ell(b)|\log\ell\). The unique internal mark minimizing the total height to three prescribed boundaries \(a,b,c\) is
\[
 \operatorname{lcm}(\gcd(a,b),\gcd(b,c),\gcd(c,a)).
\]
Each exponent is the median of its three boundary exponents. Every pairing of boundaries attains its direct minimum through this mark, by the interval criterion. The total bill equals half the sum of three pairwise bills. This supplies both a canonical glued point and a sharp excess-ideal calculation in the same integral frame.

For the owner's local test \(a=1,b=p^2\), the defect lives entirely at \(\ell=p\) and its logarithmic cost is \(2\log p\). For fixed \(p\), replacing \(p^2\) by \(p^{2r}\) leaves the polarized integral realizations at \(\ell\ne p\) and polarized rational realization at \(p\) unchanged: rescale the power map on realizations by \(p^{-r}\). The conductor is unchanged, but the minimal unpolarized integral comparison costs exactly \(2r\log p\). Here the integral lattice and its price can be read simultaneously, but no conductor-only bound for that price is possible. The prime factors in the height formula are coefficient primes \(\ell\), not new bad places of \(K\). A genuine global construction still has to compare different local models of one fixed elliptic curve and control an archimedean norm.
