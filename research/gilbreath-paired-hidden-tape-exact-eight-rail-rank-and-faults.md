# The hidden pair register loses one dimension every eight folds

[Euler's common centered-screen family](https://github.com/eliottcassidy2000/math/blob/6f6e8b775abf044d77be76dec32a20dc6304b9c6/research/gilbreath-cap-two-many-history-identical-screen-family.md) gives a divided-by-two third row of length 8k+1. Independent bit x_j toggles the two sites 8j+3 and 8j+4, for 0≤j<k. We compute the exact information and fault margin of every whole descendant row. Depth t below counts folds *after this divided seed*, not absolute prime depth or a Collatz stopping time.

**Result.** At t additional folds write t+1=8q+r, 0≤r≤7. The descendant row has rank max(k−q,0) over F₂. Its nonzero-observable coordinates are exact repetitions of k−q independent bits when q<k. The rank falls for the first time at t=7 and vanishes exactly from t=8k−1 onward. If r=0, no bit is repeated; if r=7, interior bits have eight copies but a one-bit row has just three.

## Coordinate identity and kernel

Let X(u)=Σ_j x_j u^j. For a descendant cell with left address i, use its right address j=i+t; the allowed j run from t through 8k. Since binomial coefficients are symmetric, the cell is the coefficient at j of
```
 z³(1+z)^(t+1) X(z⁸)
   = z³(1+z)^r (1+z⁸)^q X(z⁸).
```
Set j=3+s+8ℓ using unique s∈{0,…,7}. Only s that are binary submasks of r contribute, and then the read is the coarse coefficient at ℓ of (1+u)^q X(u). Cropping t≤j≤8k restricts every active rail to q≤ℓ≤k−1. Every ℓ in that range occurs on at least one rail: for r≤4 take s=r, for r=5 take s=4, for r=6 or 7 also take s=4. These choices satisfy both s≥r−4 at the left boundary and s≤5 at the right.

The surviving coarse reads ℓ=q,…,k−1 are the adjacent q-fold differences of x_0,…,x_(k−1). Each has a distinct initial x_(ℓ−q) with coefficient one and no earlier coefficients, proving their independence. For q≤k the nullity is q, with explicit basis of histories x_j=binom(j,b) mod 2 for b=0,…,q−1: taking q forward differences kills each, and their first q coordinates form a unitriangular matrix. Thus a whole depth row cannot reconstruct the original register once q>0. For any subset of positions at this one depth the rank is exactly the number of distinct active coarse indices it reaches.

## Exact repetition and fault price

Let N=k−q>0. Interior ℓ sees every submask s of r. The first ℓ=q sees only s≥r−4, and the last ℓ=k−1 only s≤5. If N=1 combine both conditions. In order r=0,…,7:
```
r           0  1  2  3  4  5  6  7
internal    1  2  2  4  2  4  4  8
first       1  2  2  4  2  3  3  5
last        1  2  2  4  2  4  3  6
singleton   1  2  2  4  2  3  2  3
```
For fixed distinct physical reads, recovering the row against e wrong replies and a known erasure locations needs precisely (2e+a+1)N reads if each of the N bits has this many physical copies, and otherwise is impossible with reads restricted to that row. To see necessity, two codewords may differ in only one coarse bit, so its selected occurrence count must exceed 2e+a. Sufficiency reads that many copies per bit and uses majority after erasures. This is a querying theorem for the supplied family, not an algorithm to find missing prime input heights.

In particular t=27 has q=3,r=4 and two copies of every surviving bit, while t=127 has q=16,r=0 and only one copy of each survivor. The former can correct one erasure using distinct reads of the whole row; the latter cannot protect against any fault even though the coarse survivor rank may be large.

Verified 52,992 rows and 2,376,960 cell identities on deterministic binary histories for 1≤k≤16. The algebra proves all k. Euler's underlying tapes are unconditional. Realizing all choices as consecutive primes remains conditional on Dickson, as in the source. The family does not supply a counterexample to the leading-one wall.

## Denser period-four comparison

[Lagrange's concurrent period-four construction](https://github.com/eliottcassidy2000/math/blob/167488e7056c89dca974d8bea985cba2865dfb37/research/gilbreath_cap_two_period_four_full_rank_phase_alias.md) edits every block. Its q=K−floor(u/4) compact bits, with u the depth after its own depth-two seed, have the following occurrence counts. Its first compact bit has one physical occurrence at every nonempty depth, so **no full-row read bank of distinct cells survives one arbitrary erasure**. For q≥2, the interior counts in phases u mod 4 = 0,1,2,3 are 1,2,2,4, while the last counts are 1,2,1,2. For the allowed single-bit rows (remainders zero and one), there is one occurrence. In fact the first bit is unique to physical index zero. Every other bit uses phase zero when it fits and the available shifted phases; clipping the last output index at 4q−3−(u mod 4) yields the endpoint counts above.

At fixed raw length 8k+4, set K=2k+1 for this denser construction. The sparse period-eight construction has fewer hidden bits but real fault redundancy: at absolute depth 30 (t=27 after the third row), it has two copies of each surviving bit, whereas the denser period-four row has only one copy per bit at that depth. This distinguishes a retained dimension from the number of physical witnesses for it.
