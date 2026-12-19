# Exact transporters and a countable seed for the tagged automorphism tower

Use the prefix model of the [tagged binary carry tower](https://github.com/eliottcassidy2000/math/blob/47635a9e0cc5b18be47d05c3e2bbeb17ad7d07c2/research/automorphism-tower-tagged-carry-limit-is-complete.md). Write P for the unrestricted product of completed wreath factors, P_m for its stage-m subgroup, H=∪P_m, and K_(n,m) for the stabilizer of the marked prefix of depth max(n−m,0) inside the n-th bank.

**Exact transporter.** For all finite m,k,
```
{g∈P : gP_mg^−1 ⊆ P_k} = ∅        if k<m,
                         = P_(k+1) if k≥m.
```
The same equality holds if P_m on the left is replaced by the direct sum of its banks. In particular the one-step enlargement is exact even when the input group carries only finite support.

To prove it, work at any n>k≥m. A vertex stabilizer in the rooted binary tree fixes exactly two vertices at the marked target depth n−k: the ancestor of its marked vertex and that ancestor's sibling. The reason is that it preserves the ancestral path and all sibling roots but still acts transitively on every deeper level of each off-path subtree. Hence the inclusion after conjugation holds iff g_n sends the ancestor at depth n−k to it or its sibling, i.e. iff g_n fixes its parent. That is exactly K_(n,k+1). There is no constraint for n≤k. For k<m use any n>m: K_(n,m) has strictly greater order than K_(n,k). The necessity of these coordinate constraints holds already for a single supported element, and sufficiency is coordinatewise.

**Successor quotients.** P_m is normal in P_(m+1), and its quotient is the product of one C₂ for every bank n>m. Each bit says whether the two children of that bank's marked parent were swapped. Thus the canonical conjugation index at each finite step is continuum, even though each finite bank only doubles. In the product topology every P_m is closed, has empty interior, and has Haar measure zero: an arbitrary finite set of coordinates leaves another nontrivial constraint; measures on finite independent coordinate sets are products of 1/2. Yet H is dense in P, since all supported elements of all completed banks already belong to H. Consequently every finite coordinate test misses the difference between the canonical limit and the unrestricted completed product. This is the exact finite-precision analogy, not a claim about actual Collatz descent.

**Countable starting group.** Replace P_0 by the direct sum G₀=⊕_n K_(n,0). Its minimal-normal tags and double centralizers again force every automorphism to act separately on the banks. Every family of bank automorphisms preserves finite support, so Aut(G₀)=P_1, not the direct sum of the next banks. Its canonical map is the same coordinate embedding on finitely supported elements. The first stage is uncountable, the later finite stages are the original P_m, and G₀ is distinct from each of them by cardinality. Its canonical limit is still H and is complete by the same normalizer argument. This gives a **countable** starting example of height omega with pairwise nonisomorphic finite-stage terms, not a finite example for Kourovka 11.123.

A projected stage can have arbitrarily many apparent returns simply because it forgets all banks deeper than its coordinate horizon. Retaining the marked containment map distinguishes these from a true tower cycle.