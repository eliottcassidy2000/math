# Sharp noisy recovery of the ternary parent at depth three

[Shannon's literal parent fibre](https://github.com/eliottcassidy2000/math/blob/37682b096984cb5ac2fac26e4879e779abeb007f/research/shannon-gilbreath-cyclic-ternary-row-two-parent-repair.md) has three row-two parents over the all-zero depth-three word, and four over any nonzero target. Here the *entire exact ternary parent* is recovered from noisy named row-two cells. Divide heights by the common positive scale so that row two is y_j=a_j+a_(j+1), and the known depth-three word is z_j=a_j xor a_(j+2). The actual-prime realization of arbitrary such two-shore carriers is still conditional.

Put D=2t+e+1 for t erroneous reports and e flagged erasures. For a nonzero z, label each physical parent cell j by the prefix XOR ρ_j=z_0 xor ... xor z_(j-1). **Both labels must have at least D cells**, even for feedback; otherwise two parents are indistinguishable. If they do, the exact cost is **D+1 adaptive or 2D fixed**. If z is zero, any one cell distinguishes the three constant parents; the exact cost is D either way, provided D cells exist.

## The two read types

The recurrence determines two independent bits, a_0 and a_1. For any j, y_j is the sum of those two bits with known complements, in one order or the other. Its response is 1 exactly when a_0 xor a_1 differs from ρ_j. Thus each report determines the candidate group (the value of a_0 xor a_1), and within one group gives the remaining sign as well; which group has its sign visible depends on ρ_j. After a known swap of 0 and 2, every physical report of a given type implements the same ternary query. The two types merge disjoint pairs of parents.

If either type is read fewer than D distinct times, the pair merged by the other type cannot be separated under the fault budget, even with feedback. Indeed, an adversary answers common values when possible and divides the differing replies between the two parents, using erasures first if needed. This proves the fixed lower bound and capacity obstruction. Fixed attainment reads D of each type and uses distance D.

For the adaptive lower bound, erase the first e attempts. Choose the pair merged by the first answered query, and give its common answer. On the next 2t attempts the adversary can keep both parents alive, because at most 2t replies are needed to split between their two lie budgets. Therefore D attempts cannot suffice.

## Adaptive attainment by a running vote

Ignore erased votes. Every nonerased reply casts a vote for its indicated group, whether or not its sign is visible. Query a fresh cell that reveals the sign of the group currently leading the vote; break ties arbitrarily. Stop at a unique parent or after 2t+2 nonerased replies.

Why this works: two distinct live parents cannot be in different groups after 2t+1 nonerased replies. For a pair in the same group G, let u be the number of wrong-group votes on queries that merge G, v the number of wrong-group votes on queries that distinguish G, and w the number of correct-group votes on queries that merge G. Each of the u+v wrong-group votes spends a lie for **both** parents; every distinguishing reply with a correct-group vote spends at least one of their combined lie budgets. With n received replies, survival of both therefore implies
```
2t >= n - w + u + v.
```
A correct vote on a query merging G can happen only when G was tied or behind just before the query. Every such step raises the vote margin by one; at most one occurs without an earlier as-yet-uncharged wrong-group vote. Formally use the potential max(0,1-margin), initially one: such a step decreases it by one, and each wrong-group vote increases it by at most one. Thus w<=u+v+1, implying n<=2t+1 for any surviving pair.

The rule respects capacity D for each type. If that many cells of one type have already been used, there are at least 2t+1 nonerased replies of that type. They fix the group and, if this type distinguishes it, the entire parent. If the parent remains unresolved, the group is merged by that type, and has strict majority among **all** replies (there are at least 2t+1 total and at most t lies). The next query therefore uses the other type. The worst case is D+1 attempts, including erasures.

For example, one wrong report plus one erasure needs **five adaptive or eight fixed** parent-cell reads. A literal alternating label tape gives the minimum available window length 2D, and any other target succeeds at the same budget iff its two prefix-XOR classes each have D sites. This is a certified noisy integer-height recovery law on the two-shore model, not recovery from a generic prime window or a proof of Gilbreath's leading wall.
