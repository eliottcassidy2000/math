# Degree-six Frobenius replication: prism duality and the exact priced bank

Use the [degree-six rank-three census](https://github.com/eliottcassidy2000/math/blob/8e2cc7e7fc95aaad06ce484ade90a878f0851a2b/research/project11_degree_six_rank_three_binary_frobenius_complete_census.md) and compare with the [two-Fano replication law in degree seven](https://github.com/eliottcassidy2000/math/blob/f4c24b5f38b13f3da4d121ed8db2218451a01b78/research/project11-two-fano-optimal-replication-and-dual-fault-budgets.md). Here the six phases are a 2×3 board: parity gives two shores, and classes modulo 3 give three opposite pairs. The triangular prism has the two shores as triangles and the opposite pairs as vertical edges.

For weight vector w of independently faultable copies, let W be total; let P run over the two shores, C over the three opposite pairs, and E over all nine prism edges. Worst-case distances for the fixed-witness evaluation model, taking the worst over all witnesses of each rank, are exactly
```
rank 2: W - max(w(P),w(C));
rank 3:     min(w(P),w(C));
rank 4:     min(w(E)).
```
A common balanced vector attains the three optimal distances simultaneously:
```
D2(W) = floor(W/2),
D3(W) = floor(W/3),
D4(W) = floor(W/3) - [W = 3 mod 6].
```
The one-copy loss at W≡3 mod 6 is entirely dual: three tight opposite pairs would force half-integer uniform weights on the parity triangles.

## Why the prism governs support

For rank two the projective rows at phases i,j agree if and only if the ratios of all coefficients are in the fixed field of their stride. The only maximal proper fixed fields are F_4 and F_8. A nonzero evaluation has zeros all in one coset modulo 2, or all in one coset modulo 3; both can be attained by choosing a coefficient pair with ratio in the respective proper field and not in F_2. This gives the rank-two formula. For rank three: a generic word has at most two zero phases; a parity-exceptional word can vanish on a parity shore; a scalar F_8 word can vanish precisely on the union of two mod-3 classes. All these maximal patterns occur. Every zero set of size at most two is contained in one of those patterns, so the minimum distance is exactly the stated minimum. This step does not conflate retaining one descent with retaining all rank-three directions.

For rank four use trace duality: the inner product of vectors with rows of powers of Frobenius is the base-field trace of the product, so the rank-four evaluations for a trace-orthogonal space are the L-dual of the rank-two code. The supports of size two that can occur range over exactly the rank-two dependent pairs, i.e. the nine prism edges. There are no smaller supports; every set of three or more phases contains an edge, as each parity shore is a clique. This proves the weighted dual formula.

## Equal prices and the joint optimum

Average the two parity weights for rank two and the three pair weights for ranks three and four. When W=3d with d odd, distance d at rank four would force each vertical pair to total exactly d. Each horizontal edge on the even shore would then have its weight complementary to the opposite horizontal edge, adding to 2d. Both must be ≥d, hence equal d. The three even-phase point weights would all be d/2, impossible. To attain all maxima, start with q copies at every phase for W=6q+r, then put r extras on distinct phases with the shores as balanced as possible:
- r=2: one on each shore.
- r=3: one in each opposite pair, with a 2–1 parity split.
- r=4: omit two extras on opposite shores and in different opposite pairs.
- r=0,1,5: any such balanced choice works.
The pair and shore formulas verify the distances in each case.

## Arbitrary positive per-slot prices for rank three

To guarantee distance d, buy at least d units in each opposite pair and each parity shore. Let the price of one physical copy be c_i>0 and let m_j be the cheaper price on opposite pair j. The exact minimum charge is
```
d * sum_j m_j + (all strict pair minima on one shore
                 ? d * min_j |c_j - c_(j+3)| : 0).
```
If the cheap choices can occupy both shores, buy d of the corresponding cheapest option per pair. Otherwise all strict minima lie on the same shore. Each purchased copy on the other shore costs a premium of at least the smallest pair gap over its own pair minimum, and at least d such copies are necessary. Flip the d purchases within one cheapest-gap pair, meeting both shores and all pairs. Thus oversupply can never beat a minimum priced bank. Independent wrong copies and known erasures use d=2e+s+1; correlated failure of all copies of a phase does not.

This prices a finite evaluation bank on a supplied model witness family at one prime. It gives neither the rank selected by the original Lean auxiliary nor a compatible lift across primes.

## Finite controls

Scanned 230,230 weight vectors of total at most 20 and checked the three distances and their simultaneous optima. Independently checked 2,187 pricing instances with six costs in {1,2,3} and target d in {1,2,3}, enumerating feasible weights of total from 3d to 4d. The analytic lower bound applies also outside that enumerated range.
