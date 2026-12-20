# Adjacent pair-sum changes have a sharper exact-seed parity floor

For the 262,144-entry tape, [Littlewood's raw parity distance](https://github.com/eliottcassidy2000/math/blob/e6160d8e3aae10f98ff61227daf857f1e3b45c49/research/littlewood-gilbreath-row110-parity-erasure-global-distance.md) is 4,096. In the measurement model where an allowed parity change flips **both sites of each of some disjoint adjacent pairs**, the sharp parity floor instead is **8,192 sites, or 4,096 simultaneous pair flips**. There are **189** minimum raw masks in this model. This is a necessary condition for exact seed recovery with mixed parities; reaching the floor only preserves row-110 parity, not its integer heights or the leading wall. In particular the mixed-parity **lane-and-cap** result of [Lagrange](https://github.com/eliottcassidy2000/math/blob/970a8f3f6d605be27815bf6198052d08e63ff08a/research/lagrange-gilbreath-wheel-mixed-parity-pair-sums-through-128.md) is not contradicted.

## Proof

The difference of two raw parity tapes with identical row-110 parity lies in the kernel of the ordinary binary adjacent-XOR difference operator to power 110. Applying 18 further differences shows the parity change is 128-periodic. Its first 128 entries belong to the span of Pascal columns j=0,…,109: those columns are independent by triangularity, killed by 110 differences, and the finite recurrence determines the full sequence from its first 110 values.

The orthogonal complement on one period is the first 18 columns. To see this, Lucas's submask rule identifies a column with a monomial in the seven address bits. Two such monomials have inner product zero unless the union of their masks is 127. A mask below 110 plus a mask below 18 sums to at most 126, so the union cannot be 127. The dimensions add to 128.

In particular each period has even weight, from the constant column. An adjacent-pair tiling of the disagreement support cannot carry an edge across a period boundary: there is no edge entering the first period, and its even weight would make one outgoing edge impossible. Induct on periods. A weight-two word in one period must have its two positions congruent mod 32, by the dual columns j=1,2,4,8,16. This cannot be a pair of adjacent positions. Hence the least permitted nonzero period weight is at least four.

For weight four, write the two disjoint internal pairs as (s,s+1) and (t,t+1). Their dual syndromes must match. The syndrome of an edge determines its starting residue mod 32: the five individual bit columns show the carry length capped at five (which low bits flip); for every higher unchanged bit r<5 the monomial bit 0 times bit r reads that unchanged bit, because bit 0 flips. These extra columns have indices 3,5,9,17, all below 18. Conversely the syndrome depends only on the two endpoint residues mod 32. So the edge starts must be congruent mod 32. There are four internal starts for each of residues 0 through 30 and three for residue 31 (127→128 is outside the period). Thus there are 31·binom(4,2)+binom(3,2)=189 masks. For example the positions 0,1,32,33 in each period attain the bound. Repeating the period 2,048 times gives 8,192 changed sites.

## Exact small replay

```js
const col=Array.from({length:128},(_,i)=>{
 let v=0;for(let j=0;j<18;j++)if((i&j)===j)v|=1<<j;return v;
});
const s=Array.from({length:127},(_,i)=>col[i]^col[i+1]);
let count=0;
for(let i=0;i<127;i++)for(let j=i+1;j<127;j++){
 if((s[i]===s[j])!==(i%32===j%32))throw Error([i,j]);
 count+=+(s[i]===s[j]);
}
if(count!==189)throw Error(count);
```
