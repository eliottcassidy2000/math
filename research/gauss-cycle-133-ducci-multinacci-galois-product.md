# Pass 148/223 — multinacci fields and independent marked conjugate choices

Manifest 000133, title only; independent integer dynamics. Continues the semisimple tensor height law in [pass 147](https://github.com/eliottcassidy2000/math/commit/c0f0d2ade0733ed1605aa13331bc3f6d9d6bbc7d). The prime-cover maximum in that general theorem simplifies for the actual odd circular Ducci family.

## Theorem
For every finite set D of distinct even degrees d>=4, the root fields of f_d(X)=X^d-X^(d-1)-...-X-1 are jointly linearly disjoint in the sense that the degree of their compositum is the product of the degrees. More precisely their joint splitting Galois group contains the direct product of the A_d acting on the named root sets. The splitting fields themselves need not be disjoint.

Proof. The theorem of [Martin, JPAA 190 (2004), 213–223](https://doi.org/10.1016/j.jpaa.2003.10.028) gives S_d for even d. Induct in increasing order. The previous subdirect product has composition factors among those of the previous S_d: project off the last coordinate repeatedly; the kernel projects injectively into that coordinate and is normal there by surjectivity. Consequently no composition factor is A_d for the new d>=6. Goursat's lemma makes the joint subgroup a fibre product over a common quotient of the previous group and S_d. The latter quotient must be trivial or C2, since otherwise it has factor A_d. Every earlier A_e maps trivially to C2 (for e=4 its abelianization is C3; for e>=6 it is perfect). Hence the product of alternating groups stays inside the fibre product, including the new A_d. Start with the single smallest degree. Each A_d is transitive, so their product is transitive on the Cartesian product of root sets. The claimed field degree follows by counting its orbit. The S6 exceptional outer automorphism does not change this argument: degree six occurs only once.

## Height consequence
Use d=n-1, k=d-1, and lambda=beta-1, with lambda_* the root in (0,1) from the positive inverse ray. For axes with multiplicities h_d, put K=product k_d^h_d, M=product (k_d/lambda_*)^h_d. The principal component of the tensor algebra is the compositum of the distinct root fields, with all copies of any one degree selecting the same root. Its embeddings select roots independently between distinct degrees, by the theorem.

For each prime p|K the principal component is p-good. Indeed if p|k then f_d(1)=-k, f'_d(1)=d(3-d)/2=1 mod p (p odd), so Hensel provides beta congruent to 1, with v_p(beta-1)=v_p(k). Thus k/(beta-1) is a unit at that embedding. If p does not divide k, beta-1 is a unit at all places above p by its norm. All these local choices can be made simultaneously in an embedding of the compositum into Q_p-bar because the distinct root fields are linearly disjoint; repeated copies select the same root. The prime-cover maximum in the previous theorem therefore equals its principal surcharge S0. In its fixed separable sign chamber the optimal primitive initial height is Theta(B^T), where

log B = log M + E[(sum_d h_d X_d)_+],
X_d = log(lambda_{*,d}/|beta_{d,i}-1|),
i uniform over the d roots, mutually independent for distinct d.

No discriminant-coprimality hypothesis remains. Repeated degrees are perfectly coupled, not fresh draws. In particular if there is only one degree, the surcharge is exactly h_d E[X_d^+]. For a mixed degree list the separate-axis surcharge is an upper bound by subadditivity of positive part. It is strictly larger if one degree has a positive log and some other degree has a negative log: the product orbit has positive probability of such an assignment, with h_d>0. Every degree has a negative log because product |lambda|=k>1 while lambda_*<1. This turns a combinatorial distinction (same-root vs separate-root registers) into an exact Archimedean price, and shows why full normal-closure independence was more than needed.

## Archive cross-links
- [Six-hole wheel and exceptional symmetric group](https://github.com/eliottcassidy2000/math/commit/703056c2964e309c45b8beef3ee04011892e2450): exceptional outer symmetries are distinct from the transitivity needed here.
- [Fibonacci tiling, Galois and lattice gas](https://github.com/eliottcassidy2000/math/commit/656266e6156db6b0826248b3a615f73728b01050): now a joint-root independence theorem on the higher Fibonacci ladder.
- [Circulant tournament rational Collatz cycles and multiplier descent](https://github.com/eliottcassidy2000/math/commit/a551aed5d01e24087c2ece50e9e3680a07aa5fd7): field norm powers distinguish named repeats from genuinely different conjugate slots.
- Peer nine-site simply connected maximal proper bank: similarly the required named transitivity is weaker than full joint symmetry. This is a comparison of exact information requirements, not an implication of one theorem by the other.

No unrestricted sign-tensor or prime-row theorem is claimed. Next: quantitative cancellation with independent distinct degrees.
