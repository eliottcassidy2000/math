# Three disjoint parity reports read the eleven-site gap budget with one error

The [raw port result](https://github.com/eliottcassidy2000/math/blob/58bf752a739e77961ec09ee693aa460157a9bc5a/research/fermat-gilbreath-eleven-site-gap-budget-deep-read.md) needs six fixed bits or five adaptive bits for one wrong raw reply. The model here is different: report the XOR of a group of depth-five-or-deeper physical cells, and use disjoint groups so that one bad physical cell corrupts at most one report. A report error can also be modeled directly. Distinct overlapping groups are *not* interchangeable with this model.

## A shared four-coordinate functional

Let e_i indicate a 12-gap at position i, with i=0,…,9. The normalized depth-five cell at column i is e_i⊕e_(i+1)⊕e_(i+4)⊕e_(i+5); depth eight is e_i⊕e_(i+8). Over F₂ the XOR of the full depth-five row is therefore h=e₀⊕e₄⊕e₅⊕e₉. On the ten wheel-admissible gap words h=0 for both three-defect words and h=1 for all eight four-defect words. (It does not distinguish Hamming weight three from four on arbitrary unrestricted 10-bit words.)

Three pairwise disjoint pools, each *identically equal to h on every 10-bit input*, are
```
{(5,0),(8,1)}
{(5,4),(8,0)}
{(5,2),(6,0),(6,3)}
```
where the coordinates are depth and zero-based column. Majority of their three reports corrects one bad report. Three reports are necessary for one arbitrary wrong bit even allowing adaptive queries: on a two-query transcript, the first answer can agree with one input class and the second with the other, giving each a consistent one-error explanation. Two reports are necessary and sufficient for one erasure.

The gains are in *readouts*, not total input cells. The disjoint majority device consumes seven physical cells, one more than the best fixed raw-bit bank. If the pool device has an issue affecting several outputs, the one-error promise may fail.

## Sharp disjoint hardware costs

Restrict now to disjoint direct pools, each of which by itself reports the target (or its complement; an invert is free). For r target copies, the minimum physical cell counts and numbers of unordered optimal banks are:
```
copies     1  2  3   4   5
cells      2  4  7  10  13
banks      2  1  6   7   1
```
Six copies are impossible even with all fifteen addresses. Indeed, there are just two useful two-cell supports, no one-cell support, and at least three cells are needed in every other pool, so six require at least 2+2+4·3=16. One cannot get a complemented target by an unshifted XOR: the restricted row rank is five and, of the 32 bit functions in the span, only h (not 1⊕h) is a classifier. Both claims can be checked by the code below. For four and five copies the lower bound on cells is 10 and 13 for the same reason. Two-erasure versus two-error noise separates raw cell count from report count; the five-copy device handles two errors while the best raw distance-five bank uses ten physical cells.

The rank of the depth-five rows before restricting to the wheel is five since their leftmost nonzero indices differ. All deeper rows lie in their span. On the ten admissible words their restricted span still has rank five, so every successful direct pool's equality to h on the menu is already a polynomial identity. At depth six no pooling can help: four cross-budget pairs have identical whole available input, including the [actual-prime collision](https://github.com/eliottcassidy2000/math/blob/1db1d4bfd46ade51df5d84263fb0152c2a7e72b0/research/fermat-gilbreath-three-exception-actual-eleven-and-deep-collision.md) reported for the two attained words.

Replay: use the witness construction through D in the [raw port replay](https://github.com/eliottcassidy2000/math/blob/58bf752a739e77961ec09ee693aa460157a9bc5a/research/fermat-gilbreath-eleven-site-gap-budget-deep-read.md), then:
```js
const target=T.reduce((m,x,i)=>m|((x.b===4)<<i),0);
const F=new Uint16Array(1<<D.length),pc=new Uint8Array(F.length),A=[];
for(let s=1;s<F.length;s++){
 const bit=s&-s;F[s]=F[s^bit]^D[31-Math.clz32(bit)].mask;pc[s]=pc[s>>1]+(s&1);
 if(F[s]===target)A.push(s);
}
if(new Set(F).size!==32||F.includes(target^((1<<T.length)-1))||
 A.filter(s=>pc[s]===2).length!==2||A.some(s=>pc[s]<2))throw Error("span");
const answer=[];
for(let r=1;r<=5;r++){
 let best=100,count=0;
 function go(i,m,k){
  if(k===r){if(pc[m]<best){best=pc[m];count=0}if(pc[m]===best)count++;return}
  if(pc[m]>=best)return;
  for(let j=i;j<A.length;j++)if(!(m&A[j]))go(j+1,m|A[j],k+1);
 }
 go(0,0,0);answer.push([best,count]);
}
if(JSON.stringify(answer)!=="[[2,2],[4,1],[7,6],[10,7],[13,1]]")throw Error("pool packing");
```

The separation between altered ports and altered derived reports is the same caution as in the [Paley shared-edge model](https://github.com/eliottcassidy2000/math/blob/35004d59718cf3c9f336648fe70f492e00a5cfb1/research/paley-seven-sparse-shared-edge-winding-bank-sharp-frontier.md). The [Golay overlap pools](https://github.com/eliottcassidy2000/math/blob/aff5aa9b244f40c7801589e3603ec1895d9a6ff3/research/rule90-golay-overlap-parity-sharp-fixed-adaptive-phase-banks.md) encode a whole field element; here the target is one bit and supports can be kept disjoint. This does not prove a new upper bound for consecutive-prime run length.
