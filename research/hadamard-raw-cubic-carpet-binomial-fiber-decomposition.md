# Raw cubic collision fibers are independent marked ternary bins

Companion to [the complete 3/6 raw-cube resonance law](https://github.com/eliottcassidy2000/math/commit/51966ffd4f6167a37f81e7450d9ce9d2ac4e1f66). This extracts exact fiber cardinality and count, rather than simply exhibiting collisions.

Use r=3k. The previous no-carry coefficient identity implies the actual polynomial equality
```
(X^r-1) U(X²) = -C(X³),
U(X)=sum u_i X^i, C(X)=sum c_i X^i
```
where u_i=Delta V_i/2, c_i=Delta S_i. At every letter u_i=c_i mod2. Reduce modulo 2: (X^r+1)C(X²)=C(X³). If C were nonzero of degree d<r, its two sides would have degrees r+2d and 3d, impossible. Hence every u_i and c_i is EVEN. This proves a stronger invariant: **the raw cubic score moment identifies the entire chiral/nonchiral position pattern at every depth**, even where it cannot distinguish the full word. A collision only flips opposite chiralities or swaps transitive and strong, never crosses these two families.

## Factorization after that pattern is fixed

Each position now has one remaining binary variable. At chiral positions let b=0,1 be the positive-sign bit, with s=2b-1; at nonchiral positions let b=0,1 choose strong/transitive, v=1+4b. Divide all differences by2. The exact rescue from the earlier polynomial test is a family of independent local bins:

For each j=0,...,k-1, the bin has up to three chiral bits at j,j+k,j+2k (call them x0,x1,x2, and set an absent bit to 0); up to two nonchiral relays, y0 at 3j/2 when j even and y2 at 3(j+k)/2 when j+k even (if the physical site is chiral, the relay is absent and set to 0). The three invariants are
```
x0+x1+x2,  y0-x0,  y2+x2 .
```
These are exactly the collision conditions from the previous theorem. All physical bit variables in these bins are disjoint once the pattern is fixed: every chiral bit is in one mod-k fiber, the relay sites are distinct multiples of3, and a site cannot simultaneously be chiral and nonchiral. Remaining nonchiral positions are directly visible. Thus the bins factor without shared-variable ambiguity.

Let a_j count the active endpoint pairs (x0,y0) and (x2,y2) where both bits are present (a_j∈{0,1,2}), b_j count the endpoint pairs with exactly one bit present, and m_j=1 iff x1 is present. Then exactly
```
D_j=2^b_j [3^a_j (m_j+1) + a_j 3^(a_j-1)]
```
different local outputs occur (take second term zero when a_j=0). The maximal fiber has size binomial(a_j+m_j,floor((a_j+m_j)/2)), at most3.

Proof: a single endpoint has two distinct comparison values. Active pair comparison has three possible values, of which exactly one leaves its x bit free (and determines y from it). For each fixed comparison vector the remaining unknown x bits and optional middle bit contribute only their sum. With ell ambiguous comparisons the sum has ell+m_j+1 possibilities, of binomial multiplicities. Summing over all 3^a vectors gives the formula; maximum is at all comparisons ambiguous and central sum.

If P is the fixed chiral pattern and R_P the count of unused nonchiral variables, its number of distinct raw cubes is exactly 2^R_P product_j D_j. No different patterns collide, so sum over P to get the entire isomorphism-shadow count. The maximum fiber for P is the product of the local maxima. This is exponentially smaller than enumerating 4^r words: only 2^r patterns, O(r) per pattern. More importantly the local binomial decomposition specifies the multiplicity of every individual raw-moment value, not just the aggregate.

Exact computation from this formula (BigInt on all patterns):
```
r    distinct raw cubes    largest fiber
3    64                    1
6    4032                  2
9    254016                4
12   15959040              4
15   1007935488            8
18   63191384064           9
```
First three match the exhaustive word-level replay. Through r18 this scans only 262144 masks at the largest depth instead of 68,719,476,736 words. This is a genuine marked information compression. A further exact transfer on chirality patterns may remove even this enumeration.

Three archive roots:
- [Mixed row-column Smith missing register](https://github.com/eliottcassidy2000/abstract-structures/commit/d06f1b807dee7b1d3e081d47690a6888fd91d365): arithmetic obstruction disappears only after retaining overlap directions.
- [Common-phase named capacities](https://github.com/eliottcassidy2000/abstract-structures/commit/2a2bb096de741a012efaaa25d3106eae7656eea1): local comparison values constrained to share one sum.
- [Neményi full nine-clock similarity classes](https://github.com/eliottcassidy2000/math/commit/f6bd0b679c7d873e62bca21a4e635d6f2fa0c57d): distinct graph classes sharing a spectral shadow need an exact fiber count.
- [Weil even moment converse decoder](https://github.com/eliottcassidy2000/math/commit/6fa309fd27a6c096c37c53956494c4adb61b3005) independently shows different moment banks' complementary reads.

Finite lex family, not a statement about all tournaments or an ordinary automorphism-tower halting reduction.
