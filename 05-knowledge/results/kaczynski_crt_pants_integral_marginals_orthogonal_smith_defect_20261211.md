# CRT pants: forgetting every proper marginal leaves an exact integral Smith defect

2026-12-11. Extends the [balanced proper-marginal collision](https://github.com/eliottcassidy2000/math/commit/358145d2046788743bbd6bb1f0dbc82433438b97) and the [flat palette pants](kaczynski_palette_pants_and_fermat_multiplier_channels_20261211.md). Here the marginal data are kept as arrays of exact multiplicities. The new feature is the complete denominator group of a canonical minimum-height lift, not another progression-count construction. This is a finite integral comparison model, not analytic Habiro descent or an absolute shtuka.

Take finite coordinate sets of sizes m_i≥2 for i=1,...,k. Let L=⊗ Z^{m_i}, with the standard Euclidean metric on its cell basis, and let ε_i sum the coordinate entries. A proper marginal is obtained by summing out one or more coordinates. Put K_i=ker ε_i, and P_i=J_i/m_i, orthogonal projection to the constant line. Then:

1. The integral kernel of all proper marginals is exactly K=⊗ K_i. Compatible integral face arrays have an integral lift. An anchor choice gives a section, but not a canonical metric choice.
2. The unique minimum Euclidean norm lift in each real fiber is the projection
```
P = I−⊗(I−P_i).
```
Its fractional residue group (P(L)+L)/L has the exact decomposition
```
⊕_(S⊆{1,...,k}) (Z/(product_(i∉S) m_i) Z)^(product_(i∈S)(m_i−2)).
```
Interpret order-one groups and zero multiplicities as zero. In particular the full denominator product is attained, even though the data do have an integral lift. For pairwise distinct prime m_i the m_i-primary part is (Z/m_i)^(product_(j≠i)(m_j−1)). For every m_i=p the factors of order p^(k−s) have multiplicity binom(k,s)(p−2)^s. This is the same norm-vs-integrality question for distinct and repeated primes, with different exact answers.
3. Any nonzero hidden integral difference has support at least 2^k. At equality it is an integer multiple of an alternating two-by-two-by-…-by-two box, so for two 0/1 configurations the minimal ambiguity is precisely a parity switch on one box.

## Integral descent and the orthogonal section

For each coordinate choose an anchor basis vector e_i of augmentation one. This gives Z^{m_i}=K_i⊕Z e_i. The direct-sum expansion of the tensor is indexed by S, the positions chosen from K_i. Summing out i kills exactly the summands with i∈S, and acts as an isomorphism on the other summands to their natural images. Thus the kernel of every face map is the all-K summand. For compatible arrays on the k immediate faces (sums on pairwise overlaps agree), each S other than the full set is seen in at least one face, and compatibility identifies the same component in every face where it survives. This reconstructs an integral lift by taking these and zero in the unseen summand. The ordinary proper marginal maps compose integrally even when the m_i share primes.

Over the reals replace each anchor line by the constant line. Fibers are translates of K⊗R, so orthogonal projection to its complement gives the unique minimum-height lift stated above. No chosen anchor is now needed. Permutations of color labels preserve this Euclidean section, but the section itself need not be integral.

## Exact denominator factors

The fractional residues of P equal, up to sign, those of ⊗(I−J_i/m_i), since the identity is integral. Put M=product m_i. The numerator of this tensor is ⊗(m_i I−J_i). Each factor's Smith diagonal is one entry 1, m_i repeated m_i−2 times, and a zero. Indeed the quotient relations m_i e_j−sum e_h impose that the differences e_j−e_1 are killed by m_i and have one primitive sum relation, leaving m_i−2 independent cyclic factors and one free coordinate. Tensoring the integral changes of basis gives a diagonal presentation; it need not be ordered for the computation of the fractional group. For the diagonal indexed by S pick m_i at i∈S and 1 elsewhere, yielding numerator d_S=product_(i∈S)m_i and multiplicity product_(i∈S)(m_i−2). Dividing by M and reducing modulo Z gives the cyclic group of order M/d_S. This proves the formula. It isolates the obstruction of using *both* a canonical orthogonal comparison and an integral lattice, even though the naked marginal diagrams glue.

## Smallest hidden support

Slice a nonzero array in K by its first coordinate. Each nonzero slice is in the (k−1)-fold hidden kernel, and there must be at least two nonzero slices because their sum is zero. Inducting gives 2^k; equality forces exactly two slices that are negatives, each recursively an alternating box. At k=1 this is just an augmentation-zero vector of support two. Thus the finite marginal shadow is intrinsically blind to a single full interaction box. This does not quantify its three-term progression counts, but explains why those examples can keep every lower face fixed while changing the joint read.
