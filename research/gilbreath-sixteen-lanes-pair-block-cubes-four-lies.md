# Genuine prime cubes give the full trusted-read lower bound through four lies

[Euler's two-lie block-parity theorem](https://github.com/eliottcassidy2000/math/blob/a27964502e7b43298b7d197bb2b113196bee1596/research/euler-two-lie-block-parity-trusted-budget.md) identifies the missing genuine-prime witness: the union of two named within-block pairs. In fact **every doubly marked sixteen-lane fiber contains a four-dimensional coordinate cube** when the lanes are grouped into eight consecutive pairs. All 128 cubes are certified by terminal prime **796,754,243**. They force the sharp number of additional trusted XORs to be exactly t for every lie allowance 0≤t≤4, after all sixteen raw reads and with every pair parity supplied free and equal to zero. This is a finite prime-parity statement, not an integer-wall result.

## General full-raw formula for pairs

Write b for the number of two-site blocks. A true word with zero block parities is a repetition of a logical word v∈F₂^b. A raw transcript has r mixed blocks, s copies of 11, and z=b−r−s copies of 00. It is immediately inconsistent with zero if r+2s>t. Otherwise set u=floor((t−r)/2)−s. A candidate logical word is consistent exactly when
```
wt(v on 00 blocks) − wt(v on 11 blocks) ≤ u.
```
This follows because a mixed block costs exactly one error regardless of its true bit, and in an equal block changing the true bit changes the error count by two.

Let K(n,d) be the largest dimension of a binary linear code of length n and distance at least d (the zero code is allowed). Fix this raw transcript and look at trusted reports along their zero branch. The allowed kernel projects injectively to the 00 blocks: any nonzero vector projecting to zero is a consistent rival. The projected code has minimum distance at least u+1 for the same reason. Conversely take an optimal such code supported entirely on the 00 blocks as the trusted kernel. A basis of its annihilator is a bank of linear trusted reports on the true logical bits, each obtainable as an XOR of one physical coordinate per named block. This proves the exact cost b−K(z,u+1) for a zero-compatible raw transcript on the unrestricted pair-block space. Fixing the raw answers in advance gives the same lower bound if raw and trusted reports are interleaved.

For fixed r+s, the largest needed cost occurs at s=0, since it leaves z unchanged and makes u as large as possible. Thus the unrestricted worst-case formula is
```
b − min_(0≤r≤min(b,t)) K(b−r, floor((t−r)/2)+1).
```
With b=8 and t≤4, this is exactly t. For distance one use the full space, for distance two the even code, and for t=4,r=0 use four check rows with distinct nonzero 4-bit column labels (distance three). The matching lower bound occurs on a transcript with r=t mixed blocks. In a restricted set it already follows if zero and every union of a fixed set of t pairs are present: every one of those true words yields the same raw transcript, using one lie in each chosen mixed block and none elsewhere. A trusted kernel that does not cut all t logical directions leaves a nonzero word of the cube.

## Exact census of genuine prime cubes

Use the same streaming sieve, rank/residue fibers and lag 32 as the [doubleton ledger](https://github.com/eliottcassidy2000/math/blob/a2ab16dad0daba513f95d52dd93444d9202c0d20/research/gilbreath-sixteen-lane-parity-marks-exact-doubleton-fibers.md). Logical block j stands for the pair of physical lanes (2j,2j+1). Scan words mapping from logical masks of weight at most four. For each marked fiber and block set A of size t, keep the maximum of the first terminal prime over all masks contained in A. A missing mask gives infinity. Minimize over A to get that fiber's first t-cube cutoff.
```
cube dimension      first in any fiber     all 128 fibers
1                          923711              796754243
2                        12183023              796754243
3                        54891527              796754243
4                       101514113              796754243
```
At the last fiber, rank phase 8 and first-prime residue 1, the witness on block set {0,1,2,3} was closed by **zero itself** at 796754243. Not all four-pair masks are needed: through 1.5 billion there are still two absent four-pair masks, 78 in phase 10/residue 11 and 204 in phase 10/residue 13 (bit masks zero-based).

For replay replace the original small-weight slot array and witness update by the following; carry over the exact sieve, shifted word h, start index and row formula.
~~~js
const slot=new Int16Array(65536).fill(-1), masks=[];
for(let m=0;m<256;m++){
  let h=0,w=0;
  for(let j=0;j<8;j++)if((m>>j)&1){h|=3<<(2*j);w++}
  if(w<=4){slot[h]=masks.length; masks.push({m,w})}
}
let tab=Array.from({length:128},()=>new Int32Array(masks.length));
// At each complete panel:
if(slot[h]>=0 && !tab[row][slot[h]])tab[row][slot[h]]=p;
// After the sieve:
const ans=[];
for(let t=1;t<=4;t++) {
  let vals=tab.map(T=>Math.min(...masks.filter(a=>a.w===t).map(a=>{
    let mx=0;
    for(let j=0;j<masks.length;j++)if((masks[j].m&~a.m)===0) {
      if(!T[j])return Infinity; mx=Math.max(mx,T[j]);
    }
    return mx;
  })));
  ans.push([Math.min(...vals),Math.max(...vals)]);
}
if(JSON.stringify(ans)!==
   "[[923711,796754243],[12183023,796754243],[54891527,796754243],[101514113,796754243]]")
   throw Error("prime cube replay");
~~~

This is an exact trusted-query result conditional on the supplied pair parities and full raw bank. It does not claim access to these trusted measurements as a computational primitive of primes, or control integer propagation.
