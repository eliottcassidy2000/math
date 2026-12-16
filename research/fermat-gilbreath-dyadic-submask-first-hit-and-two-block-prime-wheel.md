# Dyadic Pascal masks dilate first hits, but still face a two-block prime-wheel obstruction

Write D for forward absolute difference. For b=2^s choose any integer f with 0≤f<b, and j with 0≤j<b−f. Define a binary block w of length b by setting its support to {j+x : x is a binary submask of f}. Thus f=0 is a single marked cell, and f=b−1 is the full repeated block. Put E_w(a) equal to the row obtained by replacing each a_i by a_i w.

## Exact time dilation and first contact

For every nonnegative integer tape, D^b E_w = E_w D. At width two this follows by direct calculation for the three blocks (a,0), (0,a), (a,a). For j=0 compose s width-two substitutions, using (a,a) at each free binary digit and (a,0) at every other digit. The intertwining composes: doubling the spatial width doubles the time multiplier. An arbitrary allowed shift j transfers the result by translation on a two-sided tape. Its support stays inside the block, so it restricts to the same one-sided local identity; no values are imported from an earlier block. There are b(b+1)/2 different nonempty masks, indexed uniquely by their left and right support endpoints.

For 0≤r<b, the leftmost depth-r cone after a whole number k of blocks in time stays within the first block. Thus the left edge at time kb+r is (D^k a)_0 times the binary Pascal read of w at depth r. The binary factor is zero for r<j and one at r=j. Consequently if the first left-edge value exceeding h≥0 in the original tape is at depth k*, the first in the dilated tape is at **bk*+j**. This is stronger than sampling the boundary at multiples of b. It gives many nonconstant synthetic first-hit dilations, not just repetition. In particular the sparse one-hot mask is an exact sample-and-hold when j=0.

These masks are not all masks modulo a circular shift: shifts that cut the pattern at the block boundary are not covered. At width 4 the wrap mask {0,3} already fails on the two-block input (1,3). The exact finite census below shows that the nonwrapped family is exhaustive for widths 2,4,8,16 by excluding every other binary mask with four explicit small inputs. No wider exhaustiveness is claimed.

## Two long blocks cannot both dodge a prime

To use the construction as *positive candidate gaps*, give each block floor C and make its marked entries C+Ka for source letter a. Consider any odd prime ell, and let H be the least power of two at least 2(ell−1). Say a block is ell-legal if from some starting residue its b+1 cumulative addresses all avoid zero mod ell, allowing independent starts for different blocks. Thus even this relaxed test is necessary for a block of consecutive prime gaps away from ell.

Suppose b≥H(ell−1), and that the blocks for two letters a,a' with a≠a' mod ell are both legal. Then **ell divides C**. Further, if the mask has at least ell−1 marked cells, **ell divides K** as well. This is an obstruction to the mask-based lift, not a conjecture about actual prime gaps.

Proof. When ell does not divide C, a run of ell−1 filler gaps already hits every residue. If some binary position i with 2^i≥H is not free, there is a run of at least 2^i zero mask cells on the cyclic block. The linear cut splits that run into at most two pieces, and one piece still has length ≥ell−1. This is impossible. Otherwise all positions at H or above are free, so the cyclic mask is H-periodic. (The left shift j only changes the phase.) Its period sum in positive gaps is H C + 2^d K a, where d counts free positions below H. Since there are at least ell−1 periods in the block, legality forces this period sum to be zero mod ell, or the period-end addresses hit all residues. The same equation for a' forces ell|K, then ell|C, contradiction. Finally, if ell|C and ell does not divide K, choose whichever of a and a' is a unit mod ell. At every successive marked position the cumulative address advances by the same nonzero step Ka mod ell. At least ell−1 marked positions again hit all residues. This proves the second assertion.

Example: for b≥8, **no** such dilation with filler gap 2 can make both letters 1 and 3 avoid the prime 3, regardless of marked height. This uses only one block of each type and permits independent starts, not an infinite plateau. For a single odd prime the two thresholds give a concrete choice between paying divisibility in the filler and keeping fewer than ell−1 marked cells. There is also a universal obstruction to a strictly positive block morphism on the full nonnegative integer alphabet. If a width-b morphism intertwines D^b, its zero-letter block, repeated periodically, must be fixed by D^b. But on any b-periodic integer tape for dyadic b, D^b is zero modulo 2 (the parity stencil is identity plus the b-shift). Iterate and use homogeneity to get divisibility by every 2^k; bounded amplitudes then force extinction. Thus the zero-letter block must be literally zero. Any positive-gap lift on the full alphabet must relax the exact stationary intertwining, for instance by a floor that disappears after the first difference. The arithmetic next problem is to constrain such lifts on actual prime gaps, not merely synthetic tapes.

## Exact small-width replay

```js
function evolve(row,n){while(n--)row=row.slice(1).map((x,i)=>Math.abs(x-row[i]));return row;}
function sub(x,f){return (x&~f)===0;}
function classify(b) {
 const found=[];
 for(let m=1;m<(1<<b);m++){
  const w=Array.from({length:b},(_,i)=>(m>>i)&1);
  if([[1,3],[3,1],[4,5],[5,4]].every(([a,c])=>evolve([...w.map(j=>a*j),...w.map(j=>c*j)],b).every((v,i)=>v===Math.abs(a-c)*w[i])))found.push(m);
 }
 const predicted=new Set();
 for(let f=0;f<b;f++)for(let j=0;j+f<b;j++){
  let m=0;for(let x=0;x<=f;x++)if(sub(x,f))m+=1<<(x+j);
  predicted.add(m);
 }
 if(found.length!==predicted.size||found.some(m=>!predicted.has(m)))throw Error("different at "+b);
 return found.length;
}
for(const b of [2,4,8,16])console.log(b,classify(b));
console.log(evolve([1,0,0,1,3,0,0,3],4)); // wrap failure
```
