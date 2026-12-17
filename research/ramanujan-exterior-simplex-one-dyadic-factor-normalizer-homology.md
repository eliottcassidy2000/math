# Exterior-simplex invariant homology with exactly one factor of two

The [dihedral/quaternion boundary replay](https://github.com/eliottcassidy2000/math/blob/2f9c209c84781d2cf09e76f81114fe0e4b47cc12/research/weil-dyadic-exterior-face-boundary-nonlifting-orbit-homology.md) separates local nonlifting bits from homology. Here is a closed formula in every dimension for a different family: regular actions of groups of order 2r with r odd, allowing a **nonnormal** Sylow 2-subgroup. Cardinality grading includes the empty face in degree zero. This is the entire augmented simplex, not a selected sheet or directed-face complex.

Let C_k=∧^k F₂[G] with differential deleting one entry, P a Sylow subgroup of order two, Ω the set of its r two-point orbits on G, and W=N_G(P)/P. The normalizer permutes Ω. Write A_j=F₂[binom(Ω,j)] with the augmented simplex boundary δ on the pair names.

**Theorem.**
```
 H_(2j+1)(C^G) = 0,
 H_(2j)(C^G) ≅ (ker(δ:A_j→A_(j−1)))^W.
```
In particular, if U_j is the number of W-orbits of j-subsets of Ω, then the polynomial of even-degree Betti numbers, with t marking *half* the cardinality degree, is (Σ U_j t^j)/(1+t). The action of W on Ω is free, so the numerator is the average of (1+t^d)^(r/d) over element orders d of W, with multiplicity. Concretely S₃ and C₆ give respectively 1+2t+t² and 1+t²: the nonnormal Sylow leaves two arc-level classes that the cyclic action loses. At cardinality four both retain a class even though neither has a bad tetrahedron orbit. This illustrates why an exterior rank read is not a cycle read.

## Pair deletion is the connecting map, not a count

First restrict to P=<τ>. Put I=C^P and J=(1+τ)C. The quotient T=I/J has basis precisely the P-fixed faces (unions of τ-pairs), since the invariant sum of any two-element face orbit is in J. Thus T_(2j)=A_j and T is zero in odd degrees. Its chain differential is zero. We have two exact sequences of N_G(P)-complexes:
```
 0→I→C --(1+τ)→ J→0,    0→J→I→T→0.
```
C is acyclic, by the contraction that inserts a fixed chosen vertex wherever it is not present. The first sequence identifies H_k(J) with H_(k−1)(I). On the basis of T_(2j), the connecting map of the second sequence then takes a P-fixed face F to an I-cycle in degree 2j−2: lift its boundary ∂F to a chain E under 1+τ and take ∂E. Choose E by summing, for each pair in F, the face obtained by deleting just one fixed choice of member of that pair. Its boundary modulo J keeps exactly the terms that delete the other member of that same pair. In other words the composite T_(2j)→H_(2j−2)(I)→T_(2j−2) is precisely **δ**, deleting a whole pair. This calculation is equivariant, although representative choices are not.

Now induct from H_0(I)=F₂ mapping isomorphically to T_0 (an invariant singleton sum has even cardinality). Exactness gives H_(2j−1)(I)=0 because the map from T_(2j) onto the preceding even-degree kernel is surjective: δ is exact on the augmented simplex of Ω. With odd-degree homology gone, H_(2j)(I) injects into T_(2j) with image ker δ by the same sequences. This identifies not just dimensions but the precise surviving combinations of paired faces.

## Which pair cycles descend

The standard restriction/transfer move (cf. the stable-element method in [Cartan and Eilenberg, chapter XII](https://press.princeton.edu/books/paperback/9780691049915/homological-algebra)) applies directly to these invariant *chain* complexes. For completeness, restriction is inclusion C^G→C^P; transfer is the sum over a system of left cosets G/P. Transfer after restriction is multiplication by r, hence identity in characteristic two. For restriction after transfer, partition the cosets into P-orbits. A singleton coset comes from N_G(P) and contributes its conjugation action on P-invariant classes. A doubleton contributes a norm (1+τ) of a cycle in C. Such a cycle bounds in C, so its norm bounds in I. The composite on homology is therefore exactly the sum over W. This realizes every W-invariant P-class in G homology since |W| is odd; restriction is already injective. Taking W-invariants is exact, giving the Betti polynomial from the exact augmented pair simplex. Freeness on Ω follows from regularity: an n in the normalizer can stabilize Px only if nx=px for some p∈P, hence n∈P.

## When does a cycle actually use a nonlifting exterior bit?

For k=2j with j odd, the bad G-orbits are precisely the orbits of faces whose stabilizer contains an involution. Each such orbit meets the P-fixed faces in exactly one W-orbit, by Sylow conjugacy within the face stabilizer. The orbit-sum map to T^W selects exactly those pieces. Therefore the homology-to-bad-bit map at this degree is injective and its image is the space of W-invariant pair cycles ker δ. At degrees divisible by four there are no bad G-orbits at all: the signs of every possible stabilizer element are even there, since v₂(|G|)=1. A nonzero class there is a cycle in the good signed frame, not a surviving nonlifting bit.

Direct orbit-boundary replay: list every subset orbit under all left translations, then take for each adjacent degree and representatives Y the parity of faces X in a source orbit with Y⊂X. Eliminate those orbit-boundary matrices over F₂. The formula and the normalizer counts were checked for C₂, C₆, S₃, C₁₀, D₁₀, C₁₄ and D₁₄. This extends the [regular exterior count](https://github.com/eliottcassidy2000/math/blob/6488ce4cb286608f51df08e5f563d335ffe260c7/research/ramanujan-regular-exterior-defects-recover-even-order-spectrum.md) by applying the boundary before collapsing the record. [The old twisted-Burnside refinement](https://github.com/eliottcassidy2000/math/blob/d5c80ed23f810a0f78387a2a5ee5a3ba81291328/01-canon/theorems/THM-4721-twisted-burnside-on-odd-fixed-point-sets-sylow-refinement-of-even-graphs-and-tournaments-components-walsh-basis.md) also uses a normalizer after a Sylow cut, but counts invariant graphs and tournaments rather than homology. The division by 1+t is exact; the theorem does not extend to the order-eight examples by treating P as one pair. In that case intersections in restriction-transfer and intermediate stabilizers are genuinely larger.
