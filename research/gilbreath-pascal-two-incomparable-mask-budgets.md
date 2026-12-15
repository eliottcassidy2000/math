# Two incomparable suffix edits need genuinely mixed Pascal budgets

Extend [Shannon's fixed-address reduction](https://github.com/eliottcassidy2000/math/blob/9a9c2514ef2638f0a55856b285d39e7392d87666/research/gilbreath-pascal-joint-mask-fixed-address-factor.md) to an incomparable pair of edited addresses. Treat the native two-boundary algebra with uniform physical flip costs, not any claim about genuine-prime packet supply.

Strip all fixed address coordinates using Shannon's factors. The two remaining addresses have disjoint nonempty supports C,D partitioning the free coordinates; put A=2^|C| and B=2^|D|. In the incoming basis E the target H is precisely the nonempty subsets of either C or D. Hence its pure incoming weight is A+B−2. The other basis F is (e₀+e₁,e₁) on every free bit. A single terminal flip with address J has E-support F_J consisting of every superset of J. Changing bases swaps e₀ and e₀+e₁ while preserving e₁, and therefore swaps H's two terms. This makes the two-boundary budget region symmetric.

**Exact short-side classification.** If one part, say C, has one coordinate and |D|≥2, the full Pareto frontier on the free bits is

    (B,0), (2,2), (0,B).

If both have one coordinate the frontier is just (2,0),(0,2). Restore the two fixed-address multipliers on each budget separately to get the physical answer. If both |C|,|D|≥2, no explanation with at most two flips on one side can reduce the pure cost on the other. Thus any strict mixed saving must begin at (3,3) or higher on **both** sides. This last assertion is a lower bound, not a full frontier in the general incomparable case.

## Proof by support comparisons

For a terminal mask Y, put F_Y equal to the symmetric difference of its selected upsets. The saving in the needed incoming weight relative to the pure incoming word is

    2 |F_Y ∩ H| − |F_Y|.

For one selected upset with nonempty J⊆C, its intersection with H is exactly the C-supported fraction 1/B of F_J; for J⊆D use 1/A; for J meeting both parts it is empty. For J=∅ the gain is 2(A+B−2)−AB=−(A−2)(B−2). Thus **one flip on either side cannot improve the pure opposing budget** for any incomparable pair.

If A=2, take two terminal upsets indexed by the empty set and the unique singleton in C. Their symmetric difference consists of all subsets of D, **including** the empty subset. The resulting incoming correction has support only the empty subset and the singleton of C. Hence (2,2) is attained; one-side impossibility and symmetry show there is nothing else in the Pareto frontier. When B=2 the pure endpoints dominate it.

For A,B≥4 consider any two different upsets.
- If neither address is empty and they both lie in the same part, again at most the fraction 1/B (or 1/A) lies in H. If both are mixed, none lies in H.
- If one is mixed and one is nonempty pure, the mixed upset has no H intersection. The symmetric difference retains at least half the size of the pure upset: if the mixed one is contained in it, containment is strict and the mixed size at most half; otherwise their intersection is at most half the mixed size unless the pure one is contained in the mixed one, which cannot happen for these addresses. But H intersection is at most one quarter of the pure size, so no gain.
- If the two nonempty addresses lie in opposite parts, write u=2^(|C|−|J|) and v=2^(|D|−|K|). The overlap contributes uv, the H intersection of the symmetric difference is u+v, and the total gain is 2uv−(B−2)u−(A−2)v. It is nonpositive because B−2≥B/2≥v and A−2≥A/2≥u.
- If one address is empty, the symmetric difference is the complement of the other upset. For a singleton in C its gain is (A−4)(1−B/2)≤0, and the other part is symmetric. For an address of size at least two, its complement has size at least 3AB/4, while 2|H|=2A+2B−4≤3AB/4 for A,B≥4 (check equality at 4,4 and monotonicity of the difference).

This exhausts the ≤2 cases. For comparison Shannon's comparable pair already has a mixed (1,1) explanation. So comparability has an exact low-budget signature after stripping fixed coordinates, not just a change in pure costs. A direct next test for larger budgets is to classify arrangements of three upsets, where triangle overlaps can no longer be eliminated by the pair containment bounds.
