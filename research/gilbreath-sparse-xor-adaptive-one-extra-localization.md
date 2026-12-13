# Adaptive sparse XOR localization costs at most one read more than detection

The [fixed component-size theorem](https://github.com/eliottcassidy2000/abstract-structures/commit/7da7f35b8d195742323272c86d77a67745dbe7a4) gives detection cost D=N−floor(N/(k+1)), and fixed localization cost N−floor(N/(2k+1)), in an N-slot tape promised to have at most k ones. Read pairs by XOR, with a known-zero reference permitted. Here is an adaptive construction closing the entire difference except for one bit. It addresses sparse tapes as a model; it does not establish a sparsity bound for prime contacts. Assume 1<=k<=N.

## At most one component can still flip

Partition the slots into b=floor(N/(k+1)) full blocks of size k+1 and r=N mod (k+1) leftover slots. Ask a spanning tree of comparisons within each full block. Each component is known up to simultaneous complement. Denote its smaller orientation weight by a_i and write S=sum_i a_i. If flipping component i remains possible even before the leftover bits are read, it must satisfy
```
S + (k+1−2 a_i) <= k,  or equivalently 2 a_i >= S+1.
```
That is a strict majority of the sum S, so at most one marked component can still flip, including tied orientations. Every other component is already decoded exactly. The marked component's phase is genuine remaining data, not an orientation choice that may be dropped modulo global XOR; this uses the same distinction as the [marked K4 chart](https://github.com/eliottcassidy2000/abstract-structures/commit/0c59c9e61adfce42316ed7e0636cd5f4bceefa4e).

One grounded comparison resolves that orientation if necessary, and r grounded reads decode the leftovers. Cost is D+1; if b=0 just use N grounded reads, which is exact. The zero branch still requires D by the detection lower bound. Without an external reference, when b>=2 an already decoded full block supplies a known zero (it contains k+1 sites, so it is not all ones).

## Two exact residue classes

* **r=k:** the cost is exactly D. After the within-block comparisons, if no marked component remains, read the leftovers against a known zero. Otherwise compare each of the k leftovers to one fixed slot of the marked component. This gives the two possible orientations of that component plus the leftovers, which are full complements on 2k+1 sites. At most one orientation has at most k ones, so no grounded comparison is needed. A reference is unnecessary in this case, even when b=1.
* **r=0 and b>=1:** the cost is exactly D+1. If a strategy used at most D, its all-zero branch would be an optimal detection forest, necessarily with b unanchored components each of size exactly k+1 and no nontrivial grounded component. There are no wasted edges because the edge count is tight. Immediately before the last query, that query's final tree is split into two components of positive sizes u,v with u+v=k+1. Both u and v are at most k. Answer one to the last comparison: setting either entire pre-query component to one, and every other slot to zero, gives two distinct allowed tapes with the same transcript. This contradicts localization with D reads.

For b=1 and r<k the cost is N=D+1 independently: N<=2k, so there are strictly more than 2^(N−1) allowed tapes, by complementary pairs and the central layer. With no reference localization in this range is impossible because two full complements can both be allowed. More generally, for r between 1 and k−1 with b>=2, the two-value bound D or D+1 is proved here but this argument does not settle which value holds.

Examples: for N=8,k=1 the exact adaptive localization cost is 5, whereas detection takes 4 and fixed localization 6; for N=8,k=2 it is 6, the same as detection, whereas fixed localization takes 7. The saving comes from asking about the one unresolved marked component rather than orienting every component independently.

## The residual problem after the block reads is completely sharp

Suppose there is still one ambiguous block, and the two orientations leave respective capacities u,v for the r unknown leftover sites. Both capacities are nonnegative. If u+v<r, use the r star reads to its marked vertex: complementary leftovers have total weight r, so the two orientations cannot both pass. If u+v>=r, more than 2^r candidates remain, so at least r+1 binary questions are necessary, even if allowed questions need not be pair XORs. Indeed group the 2^(r+1) orientation-and-leftover descriptions into full complementary pairs. Every pair has at least one feasible element because u+v>=r, and some have both because an integer weight j can be chosen with j<=u and r−j<=v. Grounding the marked vertex and the r leftovers attains r+1. With u+v<r the star bound is a general upper bound, not necessarily an information lower bound when both capacities are tiny.

In particular any strategy that completes this block bank before probing the leftovers has a genuine D+1 worst case for every r<k: all other blocks can be zero and the marked block can have minority weight one, so the two leftover allowances are k−1 and 0. Thus any improvement in the unresolved middle residue classes would need to interleave comparisons, not merely replace our final orientation question by a cleverer one.
