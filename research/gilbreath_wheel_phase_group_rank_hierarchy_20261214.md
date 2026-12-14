# The exact wheel phase-group rank hierarchy

The [grouped wheel inverse](https://github.com/eliottcassidy2000/math/blob/600049d374242985c3485fbd628addc5a8172ad4/research/gilbreath_wheel_partition_integral_probes_20261214.md) recovers every equality partition of the named seed marks. Here we determine what can be recovered at each bound on the number of simultaneous independent phase groups and give explicit indistinguishable banks.

At prime p write π for the equality partition of n named residues, with at most p blocks. A probe chooses pairwise disjoint nonempty groups S_1,...,S_j of labels, j≤k; remaining labels need not be queried. Sum over all common phases within each group but use independent phases between groups. The probe response for type π is
```
F(S_1,...,S_j)(π)=∏_i (p−number of π-blocks meeting S_i).
```
Use the unfiltered total as the zero-group probe. We ask for linear reads of arbitrary labeled tuple weights over these equality types, not for unknown individual tuples or control of actual prime phases.

## Exactly what k groups can express

For nonempty T, let e_T indicate that all its labels are equal. Inclusion-exclusion in each equality block gives
```
number of π-blocks meeting S = Σ_{∅≠T⊆S}(−1)^(|T|+1) e_T(π).
```
So a product of at most k disjoint group probes expands into incidence functions z_τ(π)=1[τ refines π], where τ has at most k nonsingleton blocks. Conversely, take one group per nonsingleton block of such a τ and omit its singletons. In its expansion the coefficient of z_τ is ±1; the other terms are refinements obtained by deleting labels from one or more nontrivial blocks, and still have at most k nonsingleton blocks. Induction recovers every z_τ in this family integrally from these particular probes. Thus for **any p** the row module is exactly the restriction to the physically possible partitions of that truncated incidence module.

When p≥n, every partition occurs and the whole partition incidence matrix is triangular with unit diagonal. Consequently the exact rank for k groups is **the number of partitions with at most k nonsingleton blocks**, and this same number of specific probes gives an integer basis for the accessible reads. No smaller number of linear scalar reads can recover all accessible directions on arbitrary integer-weight inputs. Without a group limit complete recovery first becomes possible at k=floor(n/2): a partition can have that many disjoint pairs. For n=6 the ranks for 0,1,2,3 groups are 1,58,188,203. Indeed at least three nonsingleton blocks requires exactly three pairs here, and there are 15 such matchings; all other partitions occur already at two groups. For n=4 the single-phase rank is 12 and the missing three directions are exactly the pairings.

## A parity trade that certifies every strict boundary

Take k+1 disjoint named pairs (n≥2(k+1)). Restrict to equality types obtained by merging any subset of those pairs and leaving all other labels distinct, possible in full at p≥n. Put one unit of mass on each even subset in one bank and on each odd subset in another. Both banks have 2^k labels of tuple mass. On this subcube a truncated incidence function is identically zero unless each nontrivial block is one of the named pairs; otherwise it is a monomial in at most k of the pair indicators. The even and odd banks agree on every such monomial by flipping an unused pair. A grouped read on all k+1 pairs separates them by exactly one: each factor on a pair is p−2 plus its own merge bit. The four-site K4 pairing obstruction is the first instance, not an exception to a mean-frequency rule.

## One group at small primes

For p=2, one group can already recover the full 2^(n−1) possible equality types integrally. Use S={1}∪T for each T⊆{2,...,n}. Response 2−distinct(S) is exactly 1[T⊆B−{1}], where B is the true block containing site 1; this is the Boolean zeta matrix.

For p≥3, the rank of one-group probes is always **2^n−n** even when p<n. Write g_B for the indicator that the particular nonempty set B occurs as an actual block of π. The one-group span equals the span of all g_B: the distinct-count reads give the sums of g_B over subsets B of any complement (subtract from total number of blocks), then invert on the ordinary Boolean lattice. The constant lies in the block span since Σ_{B∋1}g_B=1. If coefficients c_B give zero on every partition with at most three blocks, compare {A,B,R} with {A∪B,R} for any disjoint nonempty A,B and remainder R, omitting R when empty. Thus c_{A∪B}=c_A+c_B. All c_B are sums of singleton coefficients, whose total is zero by testing the one-block partition. Conversely these n−1 independent dependencies are all valid. This proves the rank and shows that exactly the separate block-inclusion marginals survive a single group. No formula for ranks of the intermediate restricted p<n, k>1 bands is claimed here.

Three atlas routes: [four-site quarter-tiling Walsh channel](https://github.com/eliottcassidy2000/abstract-structures/blob/main/cards/quarter-tiling-walsh-bridge-and-stencil-inverse.md) for the parity trade, [anchored Lucas ranks](https://github.com/eliottcassidy2000/abstract-structures/blob/main/cards/marked-ray-escape/odd-failure-collar-recurrence-lucas-rank.md) for composing restricted probes without treating all probes as available, and [two-clocks provenance](https://github.com/eliottcassidy2000/abstract-structures/blob/a804533a5eb201d38734af96170121ff25ddbc7b/cards/marked-ray-escape/gilbreath-two-boundary-laurent-gluing.md) for retaining marks at the mixed apex. This is an exact wheel read hierarchy and does not bound which reads real prime gaps supply.
