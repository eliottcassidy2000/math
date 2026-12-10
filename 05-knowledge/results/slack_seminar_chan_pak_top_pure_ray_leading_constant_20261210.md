# A finite odd-part census gives the top nonzero dyadic leading constant

December 10, 2026. Applies [crossing-chain rigidity](slack_seminar_chan_pak_crossing_chain_leading_constant_20261210.md) and [Hadamard's two-state partition](chan_pak_crossing_chain_two_state_partition_20261210/README.md). Fix k>=3 and a fixed modulus 2^a. For the pure nonzero class 2^v with 3<=v<a, set
```
A = 1+2^v,
B_j = 2^(j+1)+2^(v−j)3^j   (1<=j<=v−2),
S_v = {oddpart(B_j) : 1<=j<=v−2}.
```
Then the count of distinct gains in that class up to X has leading term
```
[|S_v| − (1/2)1_(A∈S_v)] (log X)^(2k−3)
 / [(2k−3)! (log 2)^(k−1) (log 3)^(k−2)].
```
The error is O_((k,a))((log X)^(2k−4)). This is a finite formula for that coefficient, not a claim that the odd parts are always distinct.

## Eliminate the two frozen gaps

Every top-dimensional chamber freezes exactly the two gaps at one end: x_1+y_1=v−1 after possibly reflecting the whole chain. All remaining gaps are long. All other compatible chambers contribute at most the error order by the modular dimension theorem. The two ends give the same values under reflection, so only retain the left. For j=y_1, the transfer after the first overlap initializes the remaining (k−1)-arc chain with weights A and 2^x_2 B_j. Thus the full count is a positive sum over subsets of that shorter chain, with the unmarked coefficient factors c_B multiplied by A when the first arc is absent and by B_j when it is present. Its largest monomial uses every free gap with binary base at private gaps and ternary base in overlaps. This yields one common simplex volume V on free coordinates for every j before identifying collisions.

## Generic matches between marked chains

The unit-ratio partition of collisions is unchanged when comparing any two of these finitely many positive weighted models. Outside O((log X)^(2k−4)) exceptional parameters, matching preserves the path of the shorter chain: the orthant argument applies to the *linear parts* of the valuations and coefficients only affect constants. A generic match is therefore identity or reflection of the shorter chain.

For the identity matching, the private singleton equations make all private coordinates identical except possibly the first, which can shift by the integer log_2(B_j/B_j'). This is possible exactly when the two odd parts are equal. The adjacent-pair equations then keep the overlaps identical; conversely such a private shift identifies the two functions exactly on their common long ranges. A finite shift of the lower bound only affects the error term.

For the reflection matching, compare the singleton on the marked end of either model to the unmarked end of the other. Each comparison requires B_j/A and B_j'/A to be powers of two (the unweighted coefficients agree under reflection), i.e. both odd parts must equal A. Then an allowed integer shift absorbs B_j/A into the first free private gap, and the shortened chain becomes an unmarked one with the common scalar factor A. In that one group only, physical reflection divides the generic address count by two. No other reflection matches survive in full dimension.

Thus there is one full simplex density per distinct odd part, except that the odd part A contributes half a density. This proves the formula. For example at v=3,4,5 the sets have 1,2,3 elements respectively and none contains A.
