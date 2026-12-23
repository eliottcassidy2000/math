# Multi-erasure Hamming anchor floor: exact mark count and near-full dimension at that floor

2026-12-23. Extends [one-erasure Hamming anchor capacity](https://github.com/eliottcassidy2000/math/commit/e9697c957bb13ba3a033c2eec0e264a67ccd114c) and the peer [small-surplus one-erasure asymptotic](https://app.slack.com/archives/C0CR5PHT4LR/p1798037445026749). When two or more rows may be erased, near-full alphabets k=q+O(1) admit NO nontrivial robust basis at all. The next floor is about twice q, but at that floor the dimension capacity already grows superexponentially in q. A direct partition collision count gives its leading logarithm with only a polynomial-factor gap.

Let q>=3 be the alphabet size, e>=2 the number of named anchor rows that may be erased (any subset of at most e). The Hamming graph has dimension d. As in the peer theorem, each column is an equality partition of the k row names. After deletion, the retained anchors fix every graph automorphism iff each column still has at least q-1 nonempty blocks and all restricted column partitions are distinct. We allow named rows, so permutations of row names are not quotient operations.

## Exact floor even for dimension 1

Write e=2t or 2t+1, with t>=1. The smallest k admitting any robust column is

    k_min=(t+1)q-1       if e=2t,
    k_min=(t+1)q         if e=2t+1.

For k=k_min and q>=3, every robust column has exactly q blocks and its size multiset is uniquely determined:
    (t, t+1,...,t+1)    even case;
    (t+1,...,t+1)       odd case.

Proof: before erasures a valid column has q or q-1 blocks. If q-1, every block must have at least e+1 entries (losing even one block is fatal). Thus k>=(q-1)(e+1), strictly greater than the displayed minima for q>=3,t>=1. If q blocks, an erasure is fatal exactly when it deletes two whole blocks. Thus the sum of its two smallest block sizes must exceed e. If the smallest size is a, all remaining sizes are >=max(a,e+1-a). Minimize a+(q-1) max(a,e+1-a) over integers a>=1. For e=2t the unique minimizer is a=t, remaining sizes t+1 (for q>=3). For e=2t+1 it is a=t+1 and all remaining sizes equal. This proves the floor and unique profiles, which visibly withstand e erasures individually.

In particular every near-full k=q+O(1) construction that withstands one erasure ceases to work even for dimension one when e=2 and q is large. The e=2 floor is 2q-1 (one singleton and q-1 double-pairs); e=3 floor is 2q (all double-pairs). This is distinct from a general minimum-distance code over a fixed alphabet.

## Dimension capacity at the floor

Write b=t+1. The number M of individually robust named column partitions at k_min is

    M = k! / [t! (b!)^(q-1) (q-1)!]     even,
    M = k! / [(b!)^q q!]                odd.

The e-erasure robust dimension capacity A_e(q) satisfies, for fixed e and q>=3,

    M / [C_e (1+k)^e] <= A_e(q) <= M,

with a constant C_e depending only on e. Consequently

    log A_e(q) = t q log q + O_e(q)     as q -> infinity.

In stronger multiplicative terms the count M is a universal upper bound, and the construction loses only a polynomial factor O_e(q^e), not an exponential factor. Thus robust dimension at the exact mark floor is already immense for e>=2. The result is a leading logarithmic capacity theorem; it does not claim the polynomial factor is sharp.

### Proof of the polynomial collision bound

Build a conflict graph of the M fixed-profile partitions: two distinct partitions are adjacent if there is a subset of <=e row names whose deletion makes them identical. We count the neighbors of a fixed column P.

For a fixed erased set R of size at most e, P restricts to a fixed partition Q on the surviving row labels. Every candidate P' sharing Q is obtained by distributing the erased labels into surviving blocks or into new blocks containing only erased labels. No surviving block of full size b may receive any additional label. There are at most |R|+1 surviving blocks of size less than b: those touched by erasure and, in the even case, the one originally small block. There can be at most |R| entirely new blocks, all contained in R. Thus each erased label can be assigned to one of at most 2e+1 temporary named destinations, and this yields at most (2e+1)^e reconstructions (overcounts for unnamed new blocks are harmless). The fixed size profile can only reduce this number.

Summing over erased subsets, the maximum closed neighborhood size is <=(2e+1)^e sum_(j=0)^e binom(k,j) <= C_e(1+k)^e. A greedy independent set retains at least M divided by that bound, and its columns can all be combined into one anchor matrix independently: give each column any consistent naming of its blocks by alphabet symbols. After every allowed erasure, all columns have enough active symbols and no two retained partitions coincide, hence this matrix is an actual robust determining anchor list. The upper bound is the number of possible columns. Stirling's formula gives the logarithmic asymptotic.

## Two-pair coding subproblem at the first even floor

For e=2, k=2q-1, a column is a near-perfect matching of the named row labels (one singleton). For e=3, k=2q, a column is a perfect matching. Deletion-R collision has a simple graph characterization in either case: it occurs iff R is a vertex cover of the symmetric-difference edge graph of the two matchings. That graph consists of alternating even cycles and, in the near-perfect case, possibly one alternating path between the two singleton labels. So the induced partition erasure distance is the minimum vertex-cover size of an alternating component union, not just its number of changed pairs. In the perfect e=3 case, forbidden distinct pairs differ by one alternating 4- or 6-cycle (two or three required erased vertices); in the near-perfect e=2 case forbidden pairs differ by a 4-cycle, or an alternating path of length 2 or 4, and nothing else. This gives an explicit matching flip packing problem for the unresolved polynomial factor in the leading capacity theorem.

## Archive crosswalk

* [Affine deletion kernel and compound rank](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/affine-deletion-kernel-and-compound-rank.md): deleting named rows leaves a constrained residual partition, not a free assignment of all symbols. The polynomial reconstruction bound uses exactly that distinction.
* [Book-safe marked slots](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/book-triangle-trades-directed-port-cycle.md): the previous near-full regime was dominated by sparse double-pair trades; at e>=2 the floor forces a dense matching layer.
* [Walsh completion](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/balanced-clock-dyadic-walsh-cell-completion.md): ordinary one-letter redundancy and two-symbol simultaneous loss are distinct. The smallest sum of two block sizes is the exact local survival invariant.
* [July rigid line metagraph](https://github.com/eliottcassidy2000/math/commit/8e373952a59a81d1334814aafef25bf17d232b8d): the matching flip graph is another structured named quotient analogous to the folded cube, without identifying it with the general tournament metagraph.

These are exact stabilizer/erasure bounds in the Hamming automorphism group, not an algorithm for unrestricted graph isomorphism or a result about the actual Collatz or Gilbreath processes.
