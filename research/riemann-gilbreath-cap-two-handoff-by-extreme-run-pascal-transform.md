# Exact cap-three to cap-two handoff without folding the remaining row

The [cap-three odd-apex lemma](https://github.com/eliottcassidy2000/abstract-structures/blob/9b3d91b2923292b9f7acb075e228697e63c05843/abstract-concepts/gilbreath-cap-three-all-depth-extreme-run-theorem.md) gives a faster exact certificate for the first cap-two row. It keeps the locations and parity of the surviving extremes, not just the maximum extreme-run length.

Split the cap-three row into maximal runs of 0s and 3s. In each run of length ℓ write b_j=1 where the entry is 3. Its first-column Pascal transform is
`c_t = XOR { b_j : j is a binary submask of t }`, for 0≤t<ℓ.
Define the run death time as zero for an all-zero run and otherwise 1+max{t:c_t=1}. Then **the number of folds until the first cap-two row is the maximum of these death times** (zero if there are no extreme runs).

A 3 at depth d must come from an all-extreme base window by the odd-apex lemma. Inside a run, the entire difference triangle is exactly 3 times the binary XOR triangle. For that triangle row d is zero iff all of its leading differences are zero: the triangular Pascal map is invertible. Those leading differences are c_d through c_(ℓ−1), so the last nonzero c marks the precise final obstruction. At depths d≥ℓ the run has no window and contributes nothing.

Computing the Pascal vector by the binary subset zeta transform costs O(ℓ log(ℓ+1)) per run. Across the whole row the cost is O(n log(n+1)); there is no need to compute successive full absolute-difference rows after the first cap-three row. This finds a height cutoff, not by itself a safe-wall certificate. Check the intervening left entries and the first nonzero on the cap-two row separately; each of those checks can read only the needed local windows of the cap-three row.

The million-gap example has exactly two 3s at its first cap-three row, depth 140. They lie in one seven-cell run `3,0,0,0,3,0,0` starting at zero-based cell 733578. Its Pascal vector is `1,1,1,1,0,0,0`. This run alone accounts for the four extra folds to cap two, even though another extreme run has length 21. In the 2,097,152-gap prefix, the first cap-three row is already cap two at depth 160; all 524,086 extreme runs have death time zero.

## Replay
```js
const inspect=undefined;
const A=inspect(1048576,18000000),B=inspect(2097152,37000000);
if(A.d!==140 || A.high!==4 || A.three!==2 || A.witness[0][0]!==733578 ||
   B.d!==160 || B.high!==0 || B.prev!==34136077)throw Error("prime prefix handoff");
console.log(A,B);
```
