# Repairing the original row155 near-bank needs at least six swaps

The [original 4,256-read near-bank](https://github.com/eliottcassidy2000/abstract-structures/blob/f8546cde18d077f0e87b17624f3667fe989fe733/concepts/marked-path-jet-comparison/gilbreath-row155-2240-near-optimal-physical-bank.md) differs from uniform distance 2,240 on 24 pairs by ±2. **At least six replacements are necessary** to turn this particular bank into a uniform 2,240 bank, even if the proposed new reads need not be balanced. This strengthens the [three-swap search exclusion](https://github.com/eliottcassidy2000/math/blob/5bc894bd47769fdcdde67f5a0ad5044d9455f205/research/riemann-gilbreath-row155-near-ceiling-no-three-swaps.md) without enumerating swaps. It is entirely compatible with the [exact 4,256-read solution now available](https://github.com/eliottcassidy2000/abstract-structures/blob/6547c6744d9d82f5150cbc3f8ef216d1674f8d92/concepts/marked-path-jet-comparison/gilbreath-row155-exact-2240-simple-uniform-bank.md); that solution first moves away from the initial near-bank.

## Binary Gram-rank bound

Normalize each read to give zero at word 0, and let row i be its bit vector. If distances change by even integers 2e_ij, the integer change in the row-intersection Gram entry ij is e_i0+e_j0−e_ij, since intersections equal half the sum of the two weights minus the distance. Reduce this change modulo two, obtaining the matrix G. On a k-for-k replacement, subtraction becomes addition over F₂, so G=X Xᵀ, where the rows of X are the bits of word i across the 2k removed and added reads. All these rows have even parity: the weight of word i changed by an even amount, since all reference distances changed by even amounts.

The even-weight hyperplane in F₂^(2k) has dimension 2k−1 and its dot product has radical spanned by the all-ones vector. The form restricted to the hyperplane therefore has rank exactly 2k−2. It follows that rank(G)≤2k−2, regardless of whether the mask bank is balanced, or which orbits change. For this specific near-bank, rank(G)=10. Hence 2k−2≥10 and k≥6.

## Small replay independent of the search

The sparse list records [i,j,(current distance−2,240)/2], using the word order of the near-bank note. Changing the sign to target-minus-current has no effect over F₂. Recompute the list from the original literal masks to check the fixture; the rank is checked directly by the code.
```js
const E=[[1,0,-1],[6,1,-1],[8,1,1],[10,2,-1],[10,3,1],[11,4,1],[11,5,-1],[11,7,1],[11,8,-1],[12,4,-1],[12,5,1],[12,11,1],[13,1,1],[13,6,-1],[13,11,-1],[14,2,1],[14,3,-1],[14,6,1],[17,0,1],[17,6,1],[17,7,-1],[17,12,-1],[18,13,1],[18,14,-1]];
const d=Array.from({length:20},()=>Array(20).fill(0));
for(const [i,j,e] of E)d[i][j]=d[j][i]=e&1;
const G=Array.from({length:19},(_,i)=>Array.from({length:19},(_,j)=>
 (d[i+1][0]^d[j+1][0]^d[i+1][j+1])<<j).reduce((a,b)=>a|b,0));
let r=0;const piv=[];
for(let j=0;j<19;j++){
 const i=G.findIndex((x,k)=>k>=r&&((x>>j)&1));
 if(i<0)continue;
 [G[i],G[r]]=[G[r],G[i]];
 for(let k=0;k<19;k++)if(k!==r&&((G[k]>>j)&1))G[k]^=G[r];
 piv.push(j+1);r++;
}
if(r!==10||String(piv)!=="1,2,4,6,7,8,10,11,12,13")throw Error("Gram rank");
```
This is a distance-repair obstruction, not a new upper bound on the maximum uniform distance. The cut histogram records how far each pair is from target; the Gram rank instead measures how many independent binary directions the changed columns must supply. It complements the [four-column trade](https://github.com/eliottcassidy2000/math/blob/0a495fee24289f2813c265e3d5759bf8080c257f/research/cauchy-gilbreath-row155-76-distinct-physical-xor-reads.md), which preserves the entire Gram table, and the [two-frame tensor comparison](https://github.com/eliottcassidy2000/math/blob/c073ff498580d881f6fa81341ea22f720b3b9cfe/research/riemann-gilbreath-row155-two-frame-tensor-dependence.md), where the mixed entries also detect departures invisible in marginal counts.
