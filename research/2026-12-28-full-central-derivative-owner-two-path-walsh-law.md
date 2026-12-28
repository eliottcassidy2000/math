# Exact full central-arc derivative equals owner path + two-path-cover Walsh polynomial

The mixed pair parity theorem gives a linear Boolean response modulo two for the Hamilton-cycle count of a tournament with a specified converse involution and one fixed point. We determine its FULL central-arc mixed derivative over the integers, for any owner tournament and every choice of frozen cross contacts. This generalizes the transitive-owner top-degree obstruction beyond a single construction.

## Definitions

Let o be fixed by the converse involution, with pairs (a_i,b_i), i=1,...,m, named so o→a_i and b_i→o. A sign 0 denotes a_i, sign1 denotes b_i. Each cross-pair sheet is determined by one owner and one bit. Define owner tournament U with arrow i→j when the sign owned by j is the constrained one. Normalize its bit p_(ij) so, between consecutive oriented physical pair blocks, traversing in the owner-arrow direction requires the START sign t_j of block j to equal p_(ij). In the reverse traversal the same constraint holds for the same block: the cross arc is reversed while the relevant physical sign switches between entry and exit. This normalization is equivalent to requiring that both members of i beat the member of j of sign p_(ij). Put σ_e=(−1)^(p_e) for each directed owner edge e.

Freeze U and the contact bits. Let C(A) be the actual directed Hamilton-cycle count through o, counted once by starting at o, when exactly the central arcs in A point a_i→b_i (the others reverse). Define the full central mixed derivative
    D=Σ_A (−1)^(m−|A|) C(A).

For m≥2 (and with the empty two-cover convention also m=1),
    **D = Σ_(P Hamilton path of U) ∏_(e∈P)σ_e
           + Σ_({P,Q} unordered disjoint directed two-path cover of U)
               ∏_(e∈P∪Q)σ_e.**

The paths retain actual labels. A one-vertex path is allowed. No phase averaging is involved. In particular all Walsh coefficients of this top central derivative are +1, supported precisely on owner paths and two-path covers, and lie in degrees m−1 and m−2.

## Proof

In the full mixed derivative, any directed physical Hamilton cycle not using some central pair arc cancels across that pair's two choices, by literal equality of its path support. Hence every surviving cycle uses all central arcs and can be contracted to an order of m pair blocks between the first and last occurrence of o. A block with start sign t_i has end sign 1−t_i and contributes a factor (−1)^t_i in the derivative. The first and last block must have start sign 0, because they meet the fixed vertex.

For an order of pair blocks, every adjacency imposes exactly one sign on its owner. Write F for ownership pointing along the order, B for pointing backward. If BF occurs at an interior block, that block has no owner constraint; its free start sign contributes opposite signed terms and cancels exactly over the integers. The remaining ownership words are F*B*. Reversal of the block order pairs them without changing any prescribed sign (the original converse-involution symmetry); m≥2 ensures distinct orders. There are two types:

1. All arrows point along one of the reversed orders, giving an owner Hamilton path. Its terminal edge e requires terminal sign p_e=0 (otherwise nonexistent). Every other constrained block contributes its sign. Summing the order and reverse gives
       2[p_e=0] ∏_(f∈P\{e})σ_f
       = ∏_(f∈P\{e})σ_f + ∏_(f∈P)σ_f.
2. There is an internal peak, with two nonempty directed arms from the two first blocks toward a common terminal block v. The two incoming terminal edges e,f at v must prescribe equal sign. The common sign is counted once and all other owned signs once, so the paired-order contribution is
       2[p_e=p_f]σ_e ∏_(g∈P\{e,f})σ_g
       = (σ_e+σ_f)∏_(g∈P\{e,f})σ_g.
   Here P denotes the whole two-arm edge set, not a single directed path.

The degree m−1 terms give every owner Hamilton path exactly once. Each degree m−2 term deletes a terminal edge at the peak, or the final edge of a one-arm path, and is an unordered two-path cover. Conversely any complete unordered pair of directed paths has two named last vertices a,b; their actual owner edge a→b or b→a uniquely joins the appropriate terminal ends into a bitonic order up to reversal. If the receiving path is a singleton this is the one-arm case. If both paths have positive edge length this is the two-arm case (the sending arm may itself be a singleton). Hence every two-path-cover support occurs exactly once, proving the identity. The directed edge set determines its paths and unordered components, so these are DISTINCT Walsh characters.

## Uniform full-degree mod-four theorem

Write H_U for owner Hamilton-path count and P2_U for unordered two-path-cover count. By Redei H_U is odd; P2_U is also odd because there are 2^(m−1)−1 nontrivial unordered bipartitions and each factor induced path count is odd. Thus D is even for every sign bank, consistent with the existing mod-two linearity.

Expand σ_e=1−2p_e modulo four. The normalized D/2 modulo2 is an AFFINE BOOLEAN form in the actual cross sign bits:
    D/2 ≡ (H_U+P2_U)/2 + Σ_e λ_e p_e (mod2),
where λ_e is the parity of the number of Hamilton paths and unordered two-path covers containing owner edge e. It is nonzero as a linear form, since
    Σ_e λ_e ≡ (m−1) H_U + (m−2) P2_U ≡1 mod2.
Therefore **for EVERY owner tournament on m≥2 pairs, exactly half the frozen cross contact assignments give full central degree m modulo4**, and complementing every contact sign toggles that top coefficient. This extends the explicit high-degree transitive-owner construction. It does not say the lower central Walsh coefficients are zero.

The formula also yields exact moments over independent uniform cross signs. For m≥3, E D=0 and E D²=H_U+P2_U by orthogonality of distinct nonconstant characters. For m=2, E D=1 and variance1. The full derivative is therefore a literal two-grade Walsh observable of the owner graph; the second moment is not a heuristic independence count.

## Explicit strong nontrivial bank at every order

For a transitive owner 1→...→m, all p_e=0 except p_(1,m)=1, m≥3, the identity gives D=2^(m−1)−2. There is one owner Hamilton path, avoiding the exceptional long edge; each unordered nontrivial bipartition yields a unique two-path cover, and just one of those covers contains the exceptional edge (path {1,m}, the other sites in their transitive path). This recovers the previously obtained top-degree obstruction. Furthermore **every central orientation in this bank is strong**, not just some: o reaches a_1 then b_m; b_m reaches all lower pairs other than1, while a_m is directly reached from o and beats both vertices of pair1. Conversely a_m reaches b_1→o, b_m→o, the other lower representatives reach a_m, and a_1 reaches b_m. All sites can reach and be reached from o, independently of the central arcs. Hence the full-degree mod-four phenomenon persists wholly within strong converse-involutory tournaments.

## Exact replay

Independently verified the integer identity using ordinary full endpoint-subset Hamilton cycle DP on all central choices for 100 random owner/sign banks at each m=2,3,4 and 40 at m=5 (340 complete bank checks). The right side is computed by signed path subset DP on U plus unordered complementary partitions; the full top derivative is computed directly from the 2^m physical tournaments. Separately checked the affine mod-four formula on 100 random banks at each m=2,3,4,5. The signed orientation normalization is important: if an owner arrow is opposite the chosen numerical ordering, its contact bit is complemented before applying the Walsh formula. An explicit transitive bank check through m=6 recovers top degree m at every m.

Related archived [S4c multiroot reciprocity](https://github.com/eliottcassidy2000/math/commit/3f8c8e676e3d224ffa1ee0d57ddd4c79db0b1122), [node-to-edge ownership](https://github.com/eliottcassidy2000/math/commit/d2a725fe56c7c15f6e850e557d8d97953a4ed390), [signed path coupling](https://github.com/eliottcassidy2000/math/commit/19b2e11f1efee8fd66604504a1dce1503de1a96c) preserve the actual occupied arcs. The full derivative exposes the exact support that a fixed-half-path mod2 model loses. This is a Hamilton-cycle integer identity and a mod-four obstruction, not absolute Hamilton-path universality.
