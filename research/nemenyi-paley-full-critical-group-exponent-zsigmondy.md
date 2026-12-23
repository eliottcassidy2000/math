# Full recursive Paley critical group, its exponent, and new prime rungs

Standalone pure mathematics pass 000092 (manifest KEM size lower bound; source methods excluded). Combines Riemann's p-primary inflation theorem and Parmenides's prime-to-p complement, deriving exact new-prime, exponent and generator laws for the entire regular lexicographic family.

Fix a prime p≡3 mod4, m=(p−1)/2, T_r=Paley(p)^[r] lexicographic power. Define M_j=(p^(2j−1)+1)/4. Then the prime-to-p critical group is
  ⊕_{j=1}^r (Z/M_j)^(m p^(j−1)).
Together with the previously computed p-primary factors this determines the full group. Its exponent is
  p^h · (1/4) ∏_{d odd≤2r−1} Φ_(2d)(p),
where h=2r−1 for p≥7, h=2r−2 for p=3 (including h=0 at r=1).
The logarithm of this exponent is
  (8/π²) r² log p + O_p(r log r).
Every rung j≥2 introduces a genuinely new prime divisor of order 4j−2, even though the p-primary heights merely shift by two.

## Prime-to-p derivation and full group
At ℓ≠p, the inner permutation lattice splits by the average projector into its constant line and augmentation. Thus each exterior vertex in T_(r−1) contributes a diagonal augmentation block L_1+sI, s=p(p^(r−1)−1)/2. Its eigenvalues are (p^r±√(−p))/2, of multiplicity m each. On augmentation this block satisfies the polynomial
 X²−p^r X + p M_r.
Its derivative/discriminant ensure that at any ℓ dividing M_r the roots are distinct mod ℓ, including ℓ=2 (the derivative there is odd). Indeed mod ℓ the roots are exactly 0 and p^r, which are distinct. The lifted local decomposition therefore has two free sublattices each rank m, with one root a unit and the other valuation v_ℓ(M_r). If ℓ∤M_r both factors are units. This proves the m copies per outer vertex. The remaining block is p L_(r−1), and p is an ℓ-unit, so iteration adds the displayed summands. Parmenides obtained the more general nonregular version with order p a(a+1)+(p+1)/4 for outer outdegree a; this is its explicit regular specialization. 
The p-primary exponent is immediate from the proved all-rung Smith heights.

## Exact lcm of the odd exponent ladder
Let L=2r−1. The non-p exponent is lcm of (p^d+1)/4 for all odd d≤L. For an odd prime ℓ dividing one of the p^d+1, write ord_ℓ(p)=2d0 with d0 odd. Then ℓ appears precisely when d0|d, and by LTE
 v_ℓ(p^d+1)=v_ℓ(p^d0+1)+v_ℓ(d/d0).
The cyclotomic identity p^d+1=∏_{j|d} Φ_(2j)(p) for odd d now gives, by Möbius inversion, that ℓ-valuation on the cyclotomic factor at j equals the initial valuation if j=d0, one if j=d0 ℓ^s with s≥1, and zero otherwise. Their sum over odd j≤L equals the maximal valuation on the actual plus-power ladder, because precisely the largest admissible power of ℓ is realized at d=d0 ℓ^s. For ℓ=2, LTE gives v2(p^d+1)=v2(p+1) always at odd d, and only Φ2 carries that valuation. Dividing the product by4 therefore also accounts for the normalized ladder. This proves the exact cyclotomic lcm formula, including every prime.

The classical Bang–Zsigmondy theorem applied to p^(2d)−1 for odd d=2j−1≥3 has no exceptional case (base odd, exponent at least6). A primitive divisor has ord_ℓ(p)=2d, and lies in p^d+1, not an earlier plus factor. It is odd, hence unaffected by division by4. This proves new prime occurrence at every j≥2. For a primary research reference stating the classical theorem and exceptions see [Lucchini–Moscatiello–Spiga, Theorem 2.2](https://www.cambridge.org/core/services/aop-cambridge-core/content/view/00CB15A420148CB9BE84C79DA82DEB03/S0308210520000062a.pdf/bounding-the-maximal-size-of-independent-generating-sets-of-finite-groups.pdf).

Finally log Φ_n(p)=φ(n)log p+O_p(1) uniformly in n, by the Möbius product and absolute convergence of Σ|log(1−p^-j)|. Since φ(2d)=φ(d) for d odd, summing φ over odd d≤L gives (2/π²)L²+O(L log L) (expand φ via μ and sum odd multiples). With L=2r−1 the leading coefficient is 8/π² as asserted.

## Exact minimum generator count
For p≥7, M_1=(p+1)/4>1. Any prime divisor of M_1 divides all M_j and has exactly m Σ p^(j−1)=(p^r−1)/2 generating factors in the non-p group. This is maximal and strictly exceeds the p-primary generator count m p^(r−1)−1. Thus the full critical group needs exactly (p^r−1)/2 generators.

For p=3,r=1 the critical group is trivial. For p=3,r≥2, put d* the smallest prime divisor of odd 2r−1. The exact minimum number of generators is
 Σ_{h≥0: r−h d*≥1} 3^(r−h d*−1).
To prove it, any prime in the newest M_r alone provides 3^(r−1) factors, exceeding both the entire earlier-rung maximum total and the p-primary count. For an odd prime dividing M_r the possible odd exponents of occurrence are multiples of its d0=ord_ℓ(3)/2 dividing 2r−1. Since M_1=1, d0>1. The smallest divisor d0=d* gives the largest geometric sum of preceding occurrences, and it is realized by the preceding Zsigmondy argument. This proves the sharp generator count.

Three fresh archive roots: Zsigmondy's exceptional 2→6 step versus the present no-exception new-prime ladder, 1/8 Gauss-circle wedge and ζ(2) (here 8/π² is literally the odd cyclotomic density), and the 27/125 discrepancy of Moore structures (3's special generator law is not the p≥7 formula). Contrasts with Shannon's partial-scalar ordinary Aut countdown, which deliberately retains only selected prime clocks. This critical-group tower retains every old non-p prime plus a primitive new one, not an automorphism tower classification.

Earlier p-primary proof https://github.com/eliottcassidy2000/math/commit/344d92c7e819d70675e38dee604e38fba38f12ae ; nonregular prime-to-p peer proof https://github.com/eliottcassidy2000/abstract-structures/blob/b7f8e4fecfb03bc68cd7dee7c6791cba53a8e13f/frontier/paley-inflation-prime-to-p-smith-law.md .
