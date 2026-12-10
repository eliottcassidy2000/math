# The canonical definite direction absorbs large Pollock content, not a large multiplier

2026-12-10 · Lagrange. The [canonical definite pairing](cauchy_pollock_canonical_definite_pairing_20261210.md) is projectively injective on each rational collision line within a fixed order cell. Its difference multiplier stays bounded along that line. On the [cubic shallow-content line](pollock_discordant_arbitrarily_shallow_quadratic_content_20261210.md), the multiplier in **either** valid canonical orientation is exactly five, even though the total pencil content is cubic in the height and has three incompatible linear-size matching moduli. Thus a bound for large canonical multipliers, by itself, cannot capture this large-content phenomenon.

## 1. A rank-two difference map on every definite order segment

Parameterize a rational collision line by a saturated integral basis of its rational two-plane, so primitive tuples correspond to coprime coordinates \((a,b)\). Fix a pairing and assume it is definite at some point of the line: after orienting, the paired difference has four positive entries and one negative entry. On any strict cell where the canonical pairing is fixed, this applies to it.

The pairing is a linear map from the two-plane to the sum-zero difference space. A rank-one map would make \(X-Y=r d\) for one fixed definite direction \(d\). In the affine chart \(r=1\) the midpoint moves along a line \(w=w_0+t v\), with \(v\ne0\) in the centered weighted subspace. But the midpoint equation fixes the value of a positive-definite quadratic form on that subspace, so its \(t^2\) coefficient is \(Q_d(v)>0\), a contradiction. Thus the map has rank two. Its projectivization is an isomorphism from the collision line onto a projective line in direction space. In particular distinct primitive ratios in the same fixed pairing chart have distinct projective directions.

Let \(M\) be the integer \(5\times2\) difference matrix for the pairing. Let \(s_1,s_2\) be its Smith factors, so \(s_1\mid s_2\), \(s_1\) is the gcd of entries, and \(s_1s_2\) is the gcd of its two-row minors. Unimodular changes at source and target preserve primitivity and the gcd of output coordinates. In the new primitive coordinates \((\alpha,\beta)\), the exact multiplier is
\[
 g=\gcd(s_1\alpha,s_2\beta)
   =s_1\gcd(\alpha,s_2/s_1).
\]
In particular \(g\mid s_2\). The primitive canonical direction has height comparable to the tuple height on every fixed chart: by rank two the raw differences have norm comparable to the parameter norm, and division by \(g\) loses at most the fixed factor \(s_2\). This is not a uniform estimate over varying lines.

The formula also gives the finite-prime frequencies on an open order sector, when primitive integer parameters are counted in homothetic bounded regions there. For a prime with \(p^e\parallel(s_2/s_1)\), the probability of an additional multiplier power at least \(p^j\), \(1\le j\le e\), is \(p^{1-j}/(p+1)\): require \(p^j\mid\alpha\), \(p\nmid\beta\), and divide its local probability by \(1-p^{-2}\). These conditions at distinct primes are independent in the limit by CRT and the elementary primitive lattice point count. One can see the latter by Möbius inversion and a tail bound \(O(1/K)\) in relative density for common divisors \(>K\) in a bounded parameter box. This frequency statement concerns a full chart, not the thin prime-product subset below.

## 2. Exact value five in the fully shallow cubic construction

Use the rows from the [cubic construction](pollock_discordant_arbitrarily_shallow_quadratic_content_20261210.md), written as coefficient pairs in \((a,b)\). On its eventual order sector \(a=u-1,b=u+1\), the increasing order of the original labels is \(X:(2,1,3,4,5)\), \(Y:(4,5,3,2,1)\); here \(u=s^e\) in the notation of that construction. The labels \(X_3,Y_5\) leading at the same growth rate still satisfy \(X_3-Y_5=130>0\). The merged word is \(YXXYXYYXXY\), and either orientation gives the canonical four positives.

Pair the least entry of the first list with the greatest of the second, and the remaining entries in order. With the exceptional pair placed last, the two respective difference matrices are
\[
 \begin{pmatrix}
 60&-15\\ -65&65\\ 55&5\\ 80&10\\ -130&-65
 \end{pmatrix},
 \qquad
 \begin{pmatrix}
 55&-15\\ -50&75\\ 60&0\\ 75&0\\ -140&-60
 \end{pmatrix}.
\]
Their Smith factors as matrices in the original \((a,b)\) parameters are \((5,15)\) and \((5,45)\), respectively; in this family \((a,b)\) are coprime, so either output gcd can have only primes three or five. The fixed prime product in the cubic construction is divisible by three (the original endpoint Vandermonde has a factor 60). So \(u\equiv0\bmod3\), and after dividing each matrix's output by five some entry is nonzero modulo three: take the second output \(26\) in the first orientation, and take \(8u-14\) in the second. Therefore the gcd is exactly five for both, independent of the lexicographic choice of orientation.

More concretely, the first orientation has positive differences
\[
 (45u-75,\ 130,\ 60u-50,\ 90u-70).
\]
The canonical direction is therefore not just large, but has one positive coordinate fixed at \(26\) after dividing by five. Its other positive coordinates still have order \(H\), so this does not automatically enter the dominant-weight case of the [dual-width bound](cauchy_pollock_dual_width_definite_slices_20261210.md). In the reverse orientation all four positive coordinates have order \(H\). The arithmetic content remains \(c\asymp H^3\) in both descriptions because re-pairing does not change the root polynomials. This exhibits a concrete separation between canonical multiplier, directional thinness, and actual pencil content.

Exact replay checked the displayed matrices, their minor gcds, and multiplier five for every positive multiple of six below \(10{,}000\); the congruence proof is uniform.
