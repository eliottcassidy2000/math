# Exact counts of the first two Paley conference Smith profiles

[Gauss's profile classification](gauss_paley_two_dimensional_quotient_smith_spectrum_classification_20261211.md) gives all possible ranks r=s(d+2−s) for d=(p−1)/2. It does not count how many sign vectors have each profile. For p≡3 mod 4, in the full conference sign family:

* The lowest profile s=1 has exactly **4(p+1)** sign vectors.
* For p≥7 the next profile s=2 has exactly **4p(p+1)** sign vectors, precisely the one-flip neighbors of the lowest profile on a coordinate other than its distinguished ray. Neither a repeated apolar root nor a nonsplit apolar pair contributes.

These are counts of sign vectors, not of isomorphism classes. In a uniformly chosen actual two-plane quotient over F_(p^h), with p fixed and odd h→∞, the corresponding probabilities tend to those counts divided by 2^(p+1).

## Energy identifies the minimum and excludes tangency

Retain Gauss's notation t=Cᵀε. Each t_i is odd in [−p,p] and Σt_i²=p(p+1). At a nonzero residue mod p, its unique odd representative in this range is fixed; at residue zero it must be ±p. If any t_i=±p, the dot product with conference column i saturates its p nonzero signs. Hence ε off coordinate i is exactly plus or minus that column, and ε_i is either sign. Conversely these four sign vectors give one t entry ±p and others ±1 and have s=1 by Gauss's construction. Distinct rays cannot both saturate the norm. Every pure power F=cL^d vanishes on its root ray, so all s=1 cases are accounted for.

If s=2 and the apolar quadratic has a double projective root, choose it as the coordinate killing the second derivative in Y. The form is F=X^(d−1)(aX+bY), since d<p. It vanishes on a projective ray and would saturate a conference coordinate, forcing s=1. Thus there is no tangent profile.

## The split quadratic gives a two-square equation

With two distinct rational apolar roots, change coordinates to make the operator D_X D_Y. Then F=aX^d+bY^d, with both coefficients nonzero. Let A≥B>0 denote the absolute odd representatives of a,b modulo p, swapping coordinates and choosing signs as needed for this count. At each of the two axis rays the squared entries are A²,B². At the other p−1 rays, each of the two sign categories occurs d times by the quadratic character of Y/X. Thus the other squared values are C²,D², each d times, for the odd representatives of A+B and A−B. Equality A=B would give d≥3 zero residues, violating the norm. Otherwise C=A+B−p and D=A−B−p since the respective raw sums are positive even and less than 2p. The norm condition becomes

    A²+B²+d[(A+B−p)²+(A−B−p)²]=p(p+1),

or exactly

    (A−(p−1))²+B²=2.

Therefore B=1 and A=p−2 (A=p is the zero residue). The two amplitudes mod p are precisely ±1 and ±2, enabling Gauss's one-flip representation: start from the signed conference column corresponding to the ±1 linear form, choose its previously zero entry's sign to match that amplitude, and flip the entry corresponding to the ±2 linear form to match the other. On a fixed distinct ordered pair of rays the ±2 amplitude is chosen by the global conference sign, since its unflipped entry was nonzero. The ±1 amplitude is the independently inserted sign. The resulting sign vector is unique: its t entries are all nonzero mod p and therefore reconstructed from their odd residues, after which Cᵀ is invertible over Q. The pair of rays itself is unique because a degree-two least apolar operator is unique up to scalar for d≥3 (the second generator has degree d≥3). Amplitudes 1 and 2 have different absolute residues here (p≥7). This yields 4(p+1)p split sign vectors.

## A nonsplit quadratic would cost too much energy

Over F_(p²) the apolar quadratic splits into two conjugate linear forms. Its corresponding F can be written F(X,Y)=Tr(a L(X,Y)^d) for a≠0 and a linear form L whose conjugate is linearly independent. In particular L maps F_p² bijectively to F_(p²). The values L(X,Y)^d on nonzero pairs range over the roots of unity of order 2(p+1); projective rays correspond bijectively to these roots modulo ±1. The norm of a times such a root is one of two values, ±N(a). For any specified trace T∈F_p and one specified norm, at most two elements have them, since they are roots of X²−TX+N.

Again there can be no zero t residue (it would force s=1). For any one positive odd magnitude of t, at most four projective rays contribute: traces of either sign have at most eight total roots for the two norm classes, paired by r↦−r. Hence, with k=(p+1)/4, the energy is bounded below by filling the k smallest odd magnitudes four times:

    Σ t_i² ≥ 4 Σ_(j=1)^k (2j−1)² = (p+1)[(p+1)²−4]/12.

This exceeds p(p+1) for every p≥11. For p=7 the already disjoint counts 4(p+1)+4p(p+1)=256 exhaust the entire sign family. Thus all s=2 forms are the split one-flip profiles.

## From uniform signs to finite-field quotients

Sample an ordered independent pair (u,v) in F_(p^h); its span is a uniform dual two-plane, because each plane has equally many ordered bases. Then a=v/u is uniform outside F_p and independent of the uniform nonzero u. In the normalized ray coordinates, the signs are χ(u) on ray 1 and χ(u)χ(a−b) for b∈F_p, up to the common Gauss factor that does not affect rank. The indicator expansion with the quadratic character sum bound in Gauss's proof gives each prescribed p-sign pattern on a−b probability 2^(-p)+O_p(p^(-h/2)). The extra common sign is fair. Thus the rank profile frequencies converge to the stated uniform-sign counts, with error O_p(p^(-h/2)). This analyzes only the first two profiles; the distribution of the other apolar generator degrees is not determined here.
