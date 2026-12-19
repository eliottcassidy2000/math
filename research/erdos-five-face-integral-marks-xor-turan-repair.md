# Five-vertex integral marks: an exact pairwise-XOR repair

**PROVED, one-sided.** This extends the [affine four-face compiler](coordinate-hypergraph-marks-through-quadruples.md). It is a statement about named coordinate faces, not two-sided gluing or an absolute shtuka.

Take binary labels in F₂^r. Every named face of size at most five is assumed affinely independent over F₂. Append the constant row 1 and then append one row x_i XOR x_j for each edge ij of a graph G on the r binary coordinates. This repairs **every** such face at **every** prime iff G has no independent four-set. The minimum number of added pairwise-XOR rows is consequently
```
3 binom(a,2) + b a,      r=3a+b,  0≤b<3.
```
Take disjoint cliques of the three balanced sizes. Necessity of this row count is [Turán's extremal theorem for the complement](https://www.cambridge.org/core/services/aop-cambridge-core/content/view/DC9088C5B343AD3630623632833C5C63/S0963548322000141a.pdf/complete-subgraphs-in-a-multipartite-graph.pdf).

## The only obstruction has four coordinate types

For a five-face, a binary affine minor is odd. Reflecting the first point to zero by integral row operations turns its minor into a 4×4 binary determinant. Such determinants have magnitude at most 3: border the matrix with all +1 signs and replace its bottom-right block by J−2B; Hadamard gives 16|det B|≤5^(5/2). Thus the affine lift can fail only at 3. Every four-subface remains independent by the earlier argument, so a bad five-face has rank exactly four at 3 and its unique dependency has all coefficients nonzero. The constant row makes them sum to zero. Over F₃, five nonzero coefficients summing to zero must have four of one sign and one of the opposite sign.

Reflect the exceptional-sign point to zero (translate by it over F₂). This is legitimate for all lifted rows: a coordinate row or a parity row either stays the same or becomes its complement, an integral operation using the constant row. On the other four points each original coordinate is either all zero or has exactly three ones, because it must annihilate the four equal coefficients. Label a nonzero coordinate by the one point it misses. All four types occur: these are the only possible nonzero row patterns, and rank four over F₂ forces four different types.

The XOR of coordinates of two distinct nonzero types has two ones and breaks the sole F₃ dependency. Equal types, or any pair with a zero type, leave the dependency unchanged. Therefore the repair criterion for a *given named face* is an edge between two different nonzero types. If α(G)≤3, select one coordinate from each type; they cannot be independent. Conversely an independent four-set supports the five points 0 and the four columns of J₄−I₄, with every other coordinate zero. No available XOR breaks that witness. This proves the exact universal budget within the pairwise-XOR grammar, not a lower bound for arbitrary integral markings.

## Arbitrary parity rows and actual idempotents

If a fixed bank has b>0 bad faces, independently sample t uniform linear forms over F₂ and append their bit values. On the four independent difference vectors of any bad face a uniform form has a uniform four-bit read. Exactly five of the sixteen reads (the zero word and the four weight-three words) fail to repair the face. Thus t=ceil(log_(16/5)(b+1)) suffices by the union bound. In fact the normalized failure patterns use only the five coordinate types above, so b can be replaced by min(b,5^r), even if the labeled bank is arbitrarily large. Conversely, if r≥4(t+1), any t appended parity rows have a universal counterexample: split 4(t+1) coordinates into four disjoint blocks of t+1, choose a nonempty zero-sum subset of column reads in each, and assign those disjoint supports the four different types. Each added form then vanishes on each type's support, hence on the four differences. This gives a linear lower bound for universally repairing with arbitrary parity rows.

The all-prime marking map Q into the lifted Z-coordinate space can always be factored through its free image lattice Λ. Every face remains independent modulo every prime in Λ, since composing Λ→Z^k sends any dependence to a dependence. The surjection from the original coordinate module onto Λ admits an integral section, so section∘Q is an integral idempotent on the original coordinates of rank at most the lifted coordinate count. This last conversion does not assert height one on the original module.
