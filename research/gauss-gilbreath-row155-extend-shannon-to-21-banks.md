# Row 155: extend Shannon’s packing to 21 blocks

The [published 19-block bank](https://github.com/eliottcassidy2000/math/blob/df609c0cf4a65824c033b55471665274fa27f977/research/shannon-gilbreath-row155-19-disjoint-blocks-exact-puncture-banks.md) can be kept intact. Two more disjoint 76-cut blocks make **1596 distinct logical XORs** at uniform distance **840**. They also avoid all six masks needed by [Riemann’s exact +1 and +2 replacements](https://github.com/eliottcassidy2000/math/blob/c720f4827b703c72943c6e1df8c3399ac2ec5a2e/research/riemann-gilbreath-row155-19-blocks-exact-plus-one-and-two.md), so the distance 841 and 842 optima are **1600 and 1601 distinct reads**. The first corrects 420 lies. Together with the [four-pair capacity bound](https://github.com/eliottcassidy2000/math/blob/785a89b5639578f3c3b94db4f4fc370a5ae8b612/research/weil-gilbreath-row155-distinct-uniform-four-pair-capacity.md), these give a 21–56 packing bracket. Neither bound is asserted sharp.

For each new block, start from the lowest-overlap of twenty random relabelings of existing banks. Choose a conflicting cut preferentially. Try local affine square trades, favoring reductions in overlap and rejecting internal repeats. Unlike a fixed-profile pass, this can change the two scarce nine-cut inventories. The exact pointwise certificate below does not rely on optimization or on a random seed.

**General trade rule.** In a block of query masks a+U for a binary subspace U, the pair Gram entry at word difference d is zero unless d belongs to U⊥, in which case it is |U|(−1)^(a·d). Replacing the entire affine block by a+v+U therefore preserves the Gram table on the actual words if and only if v annihilates the span of actual pair differences in U⊥. This gives an all-rank generalization of the rectangle trade. It identifies the exact freedom as the quotient of that annihilator by U; one-bit blocks have no nontrivial freedom because every separator constant on the two fibers is one of the original two affine reads after normalization. Balance survives because the squared column sums are the all-ones pairing with this Gram matrix, originally zero. The two appended certificates use only rectangle trades. The calculation remains finite and does not imply prime renewal.

## Replay

Use Shannon's [literal base bank](https://github.com/eliottcassidy2000/math/blob/1a7b999999520162c28d797d2e9aaed6dcd95455/research/shannon-gilbreath-row155-19-disjoint-balanced-banks.json) in the same directory.

```js
const {coordinateWords:C,blocks}=require('./shannon-gilbreath-row155-19-disjoint-balanced-banks.json');
const extension=[[10738,30488,28566,10553,17829,11754,15265,19641,14428,23590,23083,3068,10578,28384,31852,19762,30914,20328,28840,18369,22344,18575,3785,1277,27524,30083,9502,16161,7652,3644,6557,23409,13038,23444,32266,28757,26166,20811,30109,19159,9815,7827,15375,3407,20845,5911,22998,2863,7758,26436,26919,13291,17338,8819,30940,29882,25981,22643,28313,5362,5818,12965,6086,17022,17039,13108,15131,9675,25177,15973,5080,11473,21875,5301,25319,8622],[1822,6363,3508,32010,687,23829,18937,5579,8377,9703,10923,21794,3290,16990,26294,32410,27953,2963,21647,30529,14622,26211,28761,26691,24195,19637,22694,15147,26221,21691,29596,19432,14693,11791,19341,5974,18759,20045,27218,4729,13255,29576,28309,17271,11058,7620,16226,7279,14833,9111,14020,6902,17890,7916,14064,17914,9342,30099,10702,12200,7729,9532,21464,1881,23156,12501,25069,15389,28836,30842,5929,28718,27996,23340,21303,28352]];
const B=blocks.concat(extension), seen=new Set(B.flat());
const par=x=>{let z=0;while(x){x&=x-1;z^=1;}return z;};
const more=[18087,13515,30594,27084,22429], p=27704, old=22407;
if(B.length!==21||seen.size!==1596||[...more,p].some(m=>seen.has(m)))throw Error("distinct");
const U=B[0].filter(m=>m!==old).concat(more);
if(U.length!==80||U.reduce((x,y)=>x^y,0)!==p)throw Error("upgrade");
for(const b of B)if(b.length!==76||b.some(m=>C.reduce((t,x)=>t+par(m&x),0)!==10))throw Error("balance");
for(let i=0;i<20;i++)for(let j=0;j<i;j++){
 const w=C[i]^C[j],d=b=>b.reduce((t,m)=>t+par(w&m),0);
 if(B.some(b=>d(b)!==40)||d(U)<41||d([...U,p])<42)throw Error("distance");
}
```
