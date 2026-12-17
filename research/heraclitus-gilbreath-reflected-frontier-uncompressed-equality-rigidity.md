# Equality at both reflected Pascal budgets is rigid before compression

The [odd disjoint-union generator proof](https://github.com/eliottcassidy2000/math/blob/0ee1973baf8d56c3099f7652f3f236d6030daf99/research/gauss-gilbreath-reflected-pascal-disjoint-union-generator-infinite-frontier.md) settles the minimum report count in large degree via [Ellis–Sudakov](https://arxiv.org/abs/1010.4877). It classifies the compressed mask. This note classifies the full-width mask when both the report count and the number of reflected defects are minimal at that degree. It also gives an explicit penalty for overlapping circuit columns.

Let the address cube have m bits, and let the nonzero mirror mismatch mask be invariant under complement with agreeing original endpoints. Suppose its Boolean degree is d≥3, and set
```
F(n) = 2^floor(n/2) + 2^ceil(n/2) − 2.
```
If there are exactly 2^(m−d−1) mismatched reflected pairs and exactly F(d+1) nonzero reports, then, up to address-coordinate permutation, the mask is the balanced pattern on d+1 coordinates or its complement, with all remaining coordinates free. There is no nontrivial higher-dimensional lift at simultaneous equality.

Hardy's [independent full-width proof](https://github.com/eliottcassidy2000/math/blob/4307db396f4a6d6fd19cbe4bbb0e490305b17f31/research/hardy-gilbreath-uncompressed-joint-minimum-walls-rigidity.md) also establishes the rigidity. We isolate a quantitative multi-column loss below.

## The basis-swap tax

By the [Reed–Muller minimum-word theorem](https://www.sciencedirect.com/science/article/pii/S0019995870902147), attaining 2^(m−d) truth-table ones forces the mask to be an affine flat Hx=b of codimension d. We have b≠0 and H·1=0. Take any column basis B of H, put H in systematic form on B, and let w_i count nonbasis columns containing a one in row i. Inactive zero columns have no effect. Each w_i is odd, because the total column sum is zero and the basis contributes one in that row.

A Pascal report on a set S is the parity of solutions supported in S. In particular every column basis B is a nonzero degree-d report, as is every one-column exchange that remains a basis. Replacing basis column i by a nonbasis column u stays a basis exactly when u_i=1. Now identify all nonbasis coordinates with the same additional bit y, as in the odd-generator compression. For fixed i, all w_i basis-exchange reports map to the same squarefree monomial (product over B minus {i}) times y. No other report can contribute to that monomial: it needs all d−1 specified basis coordinates and at least one nonbasis coordinate, and its original degree is at most d. Those w_i reports become exactly one. The groups for different i are disjoint, and the original basis monomial survives unchanged. On the compressed cube the equation is x_i+y=b_i because H·1=0. The flat becomes the pair (b,0),(b+1,1) on d+1 bits. Thus its report count is 2^h+2^(d+1−h)−2, with h the Hamming weight of b in these basis coordinates. In particular it is at least F(d+1) in every degree, regardless of the status of non-affine compressed masks. For any basis B of a minimum-truth-weight affine mask,
```
actual report count ≥ F(d+1) + sum_i(w_i−1).
```
In particular, intersecting supports of the systematic nonbasis columns cost at least two extra reports because the w_i are odd.

For a stronger bound, let N_I count the nonsingular |I|×|I| submatrices of the nonbasis columns on rows I, for each nonempty I⊆B. The corresponding top reports exchange exactly I for |I| nonbasis columns. They all map to the same monomial (B minus I) times y. A group of N_I originals can retain at most one report, even if lower-degree originals map there as well. The groups for distinct I have distinct images, so in fact
```
report count ≥ 2^h+2^(d+1−h)−2 + sum_(I≠empty) max(0,N_I−1).
```
Singleton I recover the first bound. For example in rank four with columns I₄ followed by (1111,0001,0001), and b=0011, the one-row tax is 2 and the two-row tax adds 3. The compressed count is 10, so the full-width lower bound rises to 15 (its actual count is 26 by the independent-column test). This is a computable lower bound, not an exact excess formula.

## Why equality forces a single circuit

At equality we have w_i=1 for every i, so the nonzero nonbasis columns have disjoint supports partitioning the basis rows. In each block there is one nonbasis column equal to the sum of that block's basis columns. Thus H is a direct sum of e simple binary circuits (and unused zero columns).

For a circuit of rank d_i, the two representations of a nonzero local target are complementary nonempty coordinate subsets of the d_i+1 circuit columns. The number of reports is 2^a+2^(d_i+1−a)−2, where a is the size of either side. For a zero local target it is 2^(d_i+1)−1, since only the full circuit is dependent. These counts multiply across circuits. The [direct-sum circuit bound](https://github.com/eliottcassidy2000/abstract-structures/blob/4030be9431905710638708abfac7a3783d7c0eea/abstract-concepts/gilbreath-affine-mirror-walls-and-circuit-code-budget.md) therefore gives at least 2^(e−1)F(d−e+2) reports. This exceeds F(d+1) when e≥2 and d≥3: F(k+1)≤2F(k), with strict inequality for k≥3, and the product must use the strict last step up to d+1. Hence e=1. On that single circuit the complementary representations must be balanced, giving the claimed full-width mask. The balanced pattern with arbitrary extra free coordinates attains both minima.

Only simultaneous equality is classified. This argument does not classify masks minimizing reports alone but having more truth-table ones, and does not construct a binary seam for consecutive primes.
