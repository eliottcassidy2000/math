# Recover all six raw seam bits with ten early-row reads

[Euclid's 64 consecutive-prime blocks](https://github.com/eliottcassidy2000/math/blob/a267f7ac60d5a65e07b4861bf785d9eacbeb3841/research/euclid-gilbreath-full-raw-prime-seam-hybrid-faults.md) realize all six unknown raw parity bits with the same fourteen known shore bits. The later-row work recovers their three-bit **output** quotient. Here the target is instead the **entire raw word**: distinguish all 64 inputs even when they produce identical depth-13 outputs.

One wrong physical report is allowed, and rereads are not. If a bank can use any cells from depth zero through the indicated depth, the sharp fixed budgets are:

| deepest allowed row | budget |
|---:|---:|
| 0 | impossible |
| 1 | 13 |
| 2 | 11 |
| 3 | 10 |

Ten is optimal even for arbitrary adaptive binary queries at unrestricted depth. But **if all six original raw cells must be included**, a ten-report fixed bank first becomes possible at **depth 5**, not depth 3. The known affine shore parities are subtracted from each answer; the fault is in one independently reported cell, not in a shared underlying raw source.

## Exact fixed budgets

Unknown raw positions are 7,...,12, zero-based in a 20-prime lane. The row-(d,j) report has linear mask consisting of the unknown positions j+h with h a bitwise submask of d; this follows from iterating adjacent xor. To correct one wrong report a fixed bank must have Hamming distance at least three.

At depth 1, each unknown bit occurs in exactly three available nonconstant reports: its original raw bit and its two incident cells of the next row. Separating a singleton flip from the all-zero input forces all thirteen reports. They suffice: an input difference of weight ≥3 is already separated by its raw report positions, and a singleton or pair has at least two distinct boundary edges in the path with fixed zero ends.

At depth 2 every report mask contains at most two variables. Form a multigraph with six variable vertices and one grounded vertex: a singleton reads an edge to ground and a pair reads an internal edge. A nonzero difference records a cut. Its complementary side may contain the ground, so requiring distance at least three gives every vertex degree at least three, including the ground (take the difference of all six variables for the ground cut). Thus at least ceil(21/2)=11 reports are necessary. One attaining bank is
```
depth 0: positions 7,9,12
depth 1: positions 6,7,8,10,11
depth 2: positions 8,9,10.
```
At depth 3 the following ten reports suffice:
```
depth 0: positions 7,8,12
depth 1: positions 7,10,11
depth 2: positions 7,8,9
depth 3: position 9.
```
For sharpness, in any adaptive tree of worst depth q each of the 64 raw words can produce q+1 distinct transcripts (no error and a lie at each position, padding shorter branches). The sets must be disjoint. At q=9, 64·10>512. This is a lower bound even without restricting the depths or the form of a binary question.

## Why retaining the full systematic raw register costs extra depth

When all six raw reports are required, the other four reports give a four-bit syndrome column for each raw variable: record in which of the four checks it appears. Correcting one lie is equivalent to all six syndrome columns being distinct and of weight at least two. A singleton raw difference must receive at least two extra confirmations, and a two-bit difference must have nonzero check response; larger raw differences already have weight at least three. Exhausting the four-check choices through depth four finds none, while depth five gives 23 choices. One is depth/position (1,8), (3,9), (5,6), (5,7).

## Replay

```js
function mask(d,j){
 let m=0;for(let h=0;h<=d;h++)if((h&d)===h&&7<=j+h&&j+h<=12)m|=1<<(j+h-7);
 return m
}
const par=x=>{let s=0;for(;x;x&=x-1)s^=1;return s};
function distance(A){return Math.min(...Array.from({length:63},(_,k)=>A.reduce((w,[d,j])=>w+par((k+1)&mask(d,j)),0)))}
const A=[[0,7],[0,9],[0,12],[1,6],[1,7],[1,8],[1,10],[1,11],[2,8],[2,9],[2,10]];
const B=[[0,7],[0,8],[0,12],[1,7],[1,10],[1,11],[2,7],[2,8],[2,9],[3,9]];
if(distance(A)!==3||distance(B)!==3)throw Error("witness");
function systematic(D){
 const Q=[];for(let d=1;d<=D;d++)for(let j=0;j<20-d;j++)if(mask(d,j))Q.push(mask(d,j));
 let n=0;
 for(let i=0;i<Q.length;i++)for(let j=i+1;j<Q.length;j++)for(let k=j+1;k<Q.length;k++)for(let l=k+1;l<Q.length;l++){
  const columns=Array.from({length:6},(_,b)=>[Q[i],Q[j],Q[k],Q[l]].reduce((s,m,v)=>s|((m>>b&1)<<v),0));
  if(new Set(columns).size===6&&columns.every(x=>x&&(x&(x-1))))n++;
 }
 return n;
}
if(systematic(4)!==0||systematic(5)!==23)throw Error("depth");
```

The six raw labels are genuinely realized on the verified prime fibre, so this counts the decoder's hidden input space, not just a formal superset. It does not recover the original prime magnitudes or make a statement about the infinite Gilbreath wall.

## Mixed fault: one lie plus one announced erasure

The full six-bit raw target needs exactly **eleven** reads, fixed or adaptive. An initial erased answer leaves the arbitrary-query ten-read lower bound for one lie. To attain it, retain the six raw cells and add the five probes (3,7), (3,9), (5,6), (5,7), (5,8), whose masks are 15,60,25,51,38. Dropping the last gives a distance-three systematic ten-bank: its four-bit syndrome columns have distinct values and each has weight at least two. The XOR of those ten reports is precisely mask 38 (after subtracting the known affine offsets). The fifth check is therefore a separate physical realization of the overall parity check. It extends distance three to distance four. Distance four corrects one lie plus one announced erasure, since deleting one position leaves distance at least three.

No systematic eleven-report bank can stop before depth five: puncture one of its nonbase reports and obtain a systematic ten-report distance-three bank, already proved impossible through depth four. Thus **depth five is sharp for both optimal systematic budgets**. This mixed-fault argument concerns the hidden six-bit raw target rather than the three-bit output budgets, and uses no depth-13 or later report.
