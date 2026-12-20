# Fixed-quota selector: a local basin of exact all-order dominance

Euler's [finite sampling transfer](https://github.com/eliottcassidy2000/math/blob/f0c0ccfa9e881e715e8fdede4320e778e763da9d/research/euler-selector-finite-poisson-and-edit-transfer.md) and Heraclitus's [matching repair](https://github.com/eliottcassidy2000/math/blob/2d0df09f591ff3c3c5af23d2920ebb05c379a72a/research/heraclitus-selector-upper-stability-with-matching-defect.md) can be strengthened from absolute error to **one-sided exact survival dominance at every omission quota** in a local basin, with no Poisson approximation.

Let J be the complementary compatibility core, k-regular on 2k vertices, partitioned into two k-vertex shores X,Y. Let d be the number of missing internal edges in X (also d in Y). For each vertex v let m_v be its missing internal degree; its cross degree is 1+m_v. Put Δ=max m_v. Let J* be two complete k-cliques joined by a perfect matching.

**Theorem.** If k≥6Δ+2, then the number c_j(J) of j-cliques in J does not exceed c_j(J*) for every j. If d>0 the inequality is strict for j=3. Thus in every finite physical fixed-quota model where survival means the omitted core labels form a clique, J* has at least as much survival as J, simultaneously for all quotas. The condition is a sufficient basin, not a claim of global optimality.

## Proof

For j=0,1,2 the counts agree by size and regularity.

For triangles, missing edges remove at least 2d(k−2)−Σ_v binom(m_v,2) internal triangles by the first two inclusion-exclusion terms. The mixed triangles number at most Σ_v binom(1+m_v,2) = 4d+Σ_v binom(m_v,2), since the isolated-shore vertex must have two cross neighbors. The sum of all missing degrees is 4d, and Σ binom(m_v,2)≤2d(Δ−1) when d>0. Hence

    c_3(J*)−c_3(J) ≥ 2d(k−2−2Δ).

This is positive under the stated condition if d>0.

For j≥4, each internal missing edge spoils binom(k−2,j−2) potential cliques, and a spoiled j-set is counted at most binom(j,2) times. Total internal loss is at least

    L_j = 2d binom(k−2,j−2) / binom(j,2).

Now a cross edge of a mixed j-clique has at least one endpoint with cross degree >1. The number of such edges is at most Σ_{v:m_v>0}(1+m_v) ≤8d. Fix one such edge xy. Every other vertex of a clique containing xy belongs to the cross neighborhood of x or y, other than x,y themselves; there are at most 2Δ such candidates. Every mixed j-clique has at least j−1 cross edges. Therefore

    M_j ≤ 8d binom(2Δ,j−2)/(j−1).

For j>2Δ+2 this upper bound is zero. For 4≤j≤2Δ+2 we have k−2≥6Δ, so

    binom(k−2,j−2)/binom(2Δ,j−2) ≥ 3^(j−2) > 2j.

Because 4 binom(j,2)/(j−1)=2j, this proves L_j>M_j whenever d>0. At j>k no mixed clique can occur either. The target matching template has no mixed cliques of size at least three, proving all the comparisons. If d=0 the original cross graph is already a perfect matching.

## Physical sampling corollaries

For r distinct omissions out of N physical sites and core size 2k, write w_j=binom(2k,j)binom(N−2k,r−j)/binom(N,r). The finite survival gap satisfies

    P(J*)−P(J) ≥ w_3 · 2d(k−2−2Δ)/binom(2k,3).

The edit coupling also sharpens when equal edge totals are known. The conditional survival contributions at j≤2 are identical, so only samples containing a changed edge and at least one more core label matter. If e edges change,

    |P(J*)−P(J)| ≤ e · r(r−1)/(N(N−1))
       · [1−binom(N−2k,r−2)/binom(N−2,r−2)].

Use zero when r<3 and usual out-of-range binomial conventions. The bracket is exact conditional probability that, given the changed pair is sampled, at least one additional core site is sampled. This refines the edge-edit transfer without any independence assumption. In the sparse-occupancy limit it gains one power of the intensity.

## Cross-archive dictionary

* [Moonshine binary wiring at treewidth two](https://github.com/eliottcassidy2000/math/blob/main/research/moonshine-wired-polarization-treewidth-two-subset-sum.md): a common separator budget alone is insufficient; named local degrees, as in the present Δ cap, retain the essential correlated capacities.
* [Y555 Toda transfer](https://github.com/eliottcassidy2000/math/blob/main/research/y555-triflection-toda-transfer-and-ramified-root-quotient.md): bipartite block transport preserves local spectral data, but closure across a seam requires another constraint; compare mixed cliques constrained at both endpoints of each cross edge.
* [Thirteen-wheel 166-bank exchange barriers](https://github.com/eliottcassidy2000/math/blob/main/research/gilbreath-thirteen-wheel-166-bank-mixed-exchange-barriers.md): a matched cut controls exchange globally, while local defects determine whether a modified construction can beat the original. Here the matching repair plus a max-degree cap gives definite sign for every quota.

This is an exact selector theorem. It does not impose the necessary prime adjacency constraint for Gilbreath itself.
