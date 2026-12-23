# Signed matching padding, exact visibility degree and a first rank-repair gap

23 December 2026, pure mathematical pass 170. [Source README](https://github.com/anthropics/crypto-notes/blob/a9d52cd52f439085d5bcb306a8c318cd258878e9/notes/000170-frege-mod-p-pigeonhole/README.md) motivates counting which partial matching observations can see a signed sum of complete matchings. The results here concern finite combinatorial signed measures and matrix deletion only, not general Frege proofs or pigeonhole refutation bounds.

Let A be an n-by-n zero-one allowed bipartite matching board with at least one perfect matching. Work over any field. Its signed matching vector assigns coefficient sgn(pi) to every allowed perfect matching pi (in characteristic 2 this is uniform weight 1), considered as a nonzero formal vector indexed by the named matchings. A read of degree k fixes k distinct cells of a partial matching S and returns the sum of all weights of extensions. Let delta(A) be the least k for which this signed vector has a nonzero read.

## 1. Exact complementary-minor criterion and deletion repair equivalence

    delta(A) = min {|S| : S is an allowed partial matching and
                            det(A[remaining rows,remaining columns]) != 0}.

This follows from the permutation determinant expansion on the literal complement of pinned cells, with overall sign +/-1 fixed by the pin. In particular delta>=n-rank(A). But equality is not automatic, because a maximum-rank minor need not have an allowed matching on its complementary cells.

**Theorem.** delta(A) is exactly the minimum number of existing ones that must be deleted to make A nonsingular. Every minimum deletion set is a partial matching and has nonzero complementary determinant.

Proof: Expand det(A+X) as a polynomial in independent update variables X on allowed cells. The coefficient of the monomial on S is zero if S is not a matching; otherwise it is +/- the complementary determinant. A deletion set D substitutes -1 on its cells, zero elsewhere. If |D|<delta all monomials surviving have zero coefficients. For a minimum visible S, choose D=S: all proper subsets have zero coefficient by definition of delta and the full monomial contributes a nonzero value. Therefore the minimum number of deletions is delta, and if any optimal deletion set were not a partial matching its full monomial would vanish. This is an exact finite version of masked rank repair; arbitrary edits at previously zero cells are not allowed.

## 2. The first gap even when every allowed cell is matchable

A matching-covered board has every one contained in some perfect matching. The following 5-by-5 board has binary rank four but delta=2:

    [1 0 0 0 1]
    [0 1 1 1 0]
    [0 1 1 1 0]
    [1 1 0 1 1]
    [1 1 0 0 1]

Right kernel is spanned by (1,0,0,0,1), left kernel by (0,1,1,0,0). The support rectangle of the outer product of these null vectors consists entirely of forbidden cells. Hence adjugate entries corresponding to allowed single edits are all zero. The board admits 12 perfect matchings and every one of its 15 allowed cells occurs in them. In particular deleting allowed cells (row1,column1) and (row2,column2) leaves five matchings, giving nonzero determinant modulo two. There are 24 optimal unordered pairs of allowed deletions. All of them have distinct rows and columns.

Matching coverage also follows from the diagonal matching: regard ones as directed arcs from a row to the corresponding column labels, and every off-diagonal allowed arc lies on a directed cycle since this digraph is strongly connected. Flip that cycle relative to the diagonal matching to use the chosen cell. (The diagonal entries themselves are already matched.)

Exhaustive audit over all square zero-one boards n=2,3,4 with a perfect matching and every one matchable: 7,495 boards, no delta versus corank gap over F_2. So this is a first-order counterexample in that restricted family. Without matching coverage a gap already occurs at order4: an unmatchable cell can increase scalar rank without ever being seen by a partial matching.

Block-diagonal sums of t copies of the displayed board give rank 4t but delta=2t (see next), so the discrepancy is not bounded by a fixed additive constant.

## 3. Optimal padding and true independent-block factorization

For any formal nonzero matching vector c, define its visibility degree as the least number of pins giving a nonzero weighted extension sum. Degree n-1 always suffices because pinning n-1 edges identifies an individual complete matching. Moreover a vector invisible on every read of degree <=n-2 exists on a board iff the board is complete, and then the entire space of such vectors is the one-dimensional alternating sign vector. Indeed pick a matching with nonzero weight. Leaving two of its edges unpinned (fixing the other n-2) gives either only this matching, a contradiction, or the swapped pair. Hence for every pair the two cross cells must be present. The original matching and these required cross cells comprise all of K_(n,n). On the complete board the pair-extension equations force c(pi transposed)=-c(pi); transpositions connect the permutation group, so c is proportional to sign, which satisfies every condition. This proof applies over every field including F_2.

For disjoint boards with independent perfect matchings, signed tensor padding adds visibility degrees exactly. A pin splits across the boards; weighted extension sums multiply. If total degree is below the sum of individual degrees, at least one factor vanishes. Conversely independently choose minimum witnessing pins in each block. Thus the earlier 5-by-5 gap amplifies under disjoint block sums, and a full t-site signed permutation block adds exactly t-1 blind degrees, the greatest possible for such a block. For the full product of complete blocks, the vector invisible below sum(t_i-1) is uniquely their signed tensor, since holding every other block fully identified and leaving two edges unfixed in one factor forces the same transposition relations. This distinguishes adding a new independent padded component from merely increasing the numerical degree of one global constraint.

## Finite audit and historical roots

Exact rank via binary elimination; enumerate matchings and their remaining minors to obtain delta. 7,495 matching-covered boards n<=4 checked (n=2,...,4); displayed order5 board enumerated all 12 matchings and all allowed deletion pairs.

- [Weil's weighted skew/Pfaffian repair](https://github.com/eliottcassidy2000/math/commit/9cb9f8428ab130ef0b91ef0040111a0787d70e0a): complementary alternating Pfaffian versus determinant.
- [Ferrers zero-diagonal exact rank repair](https://github.com/eliottcassidy2000/math/commit/14fe6519ddda035fede5dcc5b2dba86eb6ceddb6): separate admissible edit geometry from numerical corank.
- [Cactus exact orientation fibers](https://github.com/eliottcassidy2000/math/commit/427498599b545f00fbc29cbd9bb446bf803a63f3): a binary shadow can hide exact overlap capacity.
- [Shannon's physical Laplacian radical repair](https://github.com/eliottcassidy2000/math/commit/1cd0ec86e1ed9a62061459cafa075cd60b5c7057): rank-one updates can fail on a named residual support rectangle, even when a scalar rank says only one direction is missing.

No unrestricted proof-complexity bound or claim about Chan–Pak is made.