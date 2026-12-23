# Exact Ferrers edit tariff for every binary square of rank at most two

Rotation 84/223 (058). Source theme only: a low-rank pattern and a sparse discrepancy are distinct geometric descriptions. No MinRank or cryptographic analysis. This is public binary matrix/Tournament-tiling geometry.

For an n×n binary board let δ(A) be minimum cell flips to a Ferrers board, allowing arbitrary row/column permutations (one shoreline prefix of ones per row, lengths sorted). The user’s 8×8 full maximum was previously proved 20; here we isolate rank≤2 exactly.

**Theorem.** Among binary n×n matrices of F2 rank at most2:
- n even 2k: maximal δ=k².
- n odd 2k+1≥3: maximal δ=k²+1 except n9, at which maximum18 (instead of17).
- n1 gives0.
For even n the full nonzero multiplicity extremizer is uniquely the two balanced off-diagonal blocks. For odd n≥17 unique full nonzero multiplicity extremizer has matching row and column triples (1,k,k). Smaller exceptions checked exactly (n9 uniform3,3,3; n15 has additional uniform5,5,5). Consequently 8×8 rank≤2 maximum16, a definite gap from global20.

## Exact weighted 3×3 dictionary
Rank at most1 is already Ferrers. For rank2 choose factorization A=UV with row/column factors in F2². Ignore zero factors; among three nonzero row types and three nonzero column types dot product is zero for exactly one opposite type, so paired labels give 3×3 crown with zeros diagonal and ones offdiagonal. Write a_i,b_i multiplicities. Duplicates need not split in an optimal Ferrers edit: fix column order and choose same optimal prefix for identical input rows. Group those rows contiguously by their prefix; then for each identical input column type choose the same optimal suffix of rows. Costs linear when moving a suffix boundary within an equal-row block, so can choose boundaries between those blocks. Hence the optimum is attained on quotient with three row/column weights, and
    δ(a,b) = min_permutations(i,j,k) [ a_i min(b_i,b_j+b_k) + a_j min(b_j,b_k) ].
For column order i,j,k, row with zero at first position chooses all ones or allzero; row with zero in middle chooses prefix before zero or allones; row with zero at last is already Ferrers. These are all possibilities relevant to minimum. Zero factor rows/columns can be appended without cost; to upper bound, extend any deficient multiplicities to n by duplicates (restriction cannot increase minimum).

In particular choose any singled-out i, set its row to allones, and choose optimal order for j,k. Gives
    δ≤a_i b_i+min(a_j,a_k)min(b_j,b_k)
      ≤a_i b_i+floor((n−a_i)/2)floor((n−b_i)/2).
Choose i with a_i+b_i≤floor(2n/3), since sums each n. This reduces to a TWO INTEGER variable scalar bound.

## All-order maximum
For n even, put s=a_i+b_i. Relax floors; bound ≤s²/4+(n/2−s/4)², convex s∈[0,2n/3], endpoints n²/4 and2n²/9. Thus max n²/4 and equality requires s=0 and balanced other two weights on both axes. Achieved by a=b=(0,k,k).

For odd n=2k+1, write a_i=2u+α,b_i=2v+β with α,β∈{0,1}, t=u+v. Scalar bound minus k² becomes
    −kt+5uv+2uβ+2vα+αβ.
If α=β=0, t≤(2k+1)/3, use uv≤t²/4; bound nonpositive for k≥3.
If α=β=1, t≤(2k−2)/3, use uv≤t²/4; bound ≤1+t(5t/4−k+2)≤1 when k≥7, strictly <1 if t>0 and k≥8.
If exactly one parity odd, t≤(4k−1)/6. Optimize 5uv+2v at fixed t: ≤5t²/4+t+1/5. Hence surplus ≤t(5t/4−k+1)+1/5≤1/5 for k≥5, i.e. integer≤0.
Thus k≥7 bound k²+1, uniquely at a_i=b_i=1 for k≥8. Remaining two weights must balance at k each for equality. The crown (1,k,k) attains k²+1 directly from permutation formula. Finite k1..6 scalar bounds and quotient enumeration give n3,5,7,9,11,13 maxima2,5,10,18,26,37; n9 achieved a=b=(3,3,3). At n15 uniform(5,5,5) also attains50.
For the stated unique full-weights cases no zero-row padded board can attain equality: occupying any missing row by one of the three factor types preserves or increases edit distance; at least one choice violates the necessary multiplicity pattern for equality at size n. Similarly columns.

## Replay
Enumerated all pairs of nonnegative three-part ordered compositions of n through36, evaluating six permutations per pair; compared scalar upper bound directly through50. Exact n8 result16, n9=18, n10=25, n15=50, n27=170. These are weighted public finite counts, not a rank repair or cryptographic decoding algorithm.

## Archive bridge
- [Ferrers threshold rank sum](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/ferrers-threshold-communication-rank-sum.md): sorted suffix types are the actual nested structural read.
- [Binary matrix graph distortion rigidity](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/guarded-computation/binary-matrix-rank-optimal-surrogate-rigidity.md): rank distance and Hamming-to-Ferrers tariff are distinct; the exact rank2 crown explains first gap.
- [Zeckendorf–Ferrers minors and fixed rank twin wheel](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/heraclitus-zeckendorf-ferrers-minors-and-fixed-rank-twin-wheel.md): grouping equal rows/columns is essential and the paired weights are preserved in the crown.
- Peer [Ferrers anchored shell rank/compression work](https://github.com/eliottcassidy2000/math/commit/074ead16cd5557906249429ac71011103ad42aa3) similarly reduces a large board to a few actual geometric parts; ours is exact rank2 and arbitrary dimensions.

Next: exact rank3 8×8 tariff (seven row/column types form the Fano incidence complement). Not a global Erdős #151 proof or a claim about the general rank3 case.
