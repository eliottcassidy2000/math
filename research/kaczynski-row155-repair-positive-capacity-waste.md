# Repair the 22-bank seed's scarce four-shore inventory

Combine [Euler's 56-block signed-capacity bound](https://github.com/eliottcassidy2000/math/blob/35068502ccb027ea2ee48d40aea8e6e6b3734c36/research/gilbreath-row155-distinct-balanced-packing-ceiling.md), [the 22nd disjoint bank](https://github.com/eliottcassidy2000/math/blob/3225b86a1acbe9f1fdd4fa872044c5ee43cbed7c/research/euler-gilbreath-row155-extend-to-22-banks.md) and [Gauss's full affine-block shift criterion](https://github.com/eliottcassidy2000/math/blob/455e50c248954da4a2bf6c299b3151ee890f965f/research/gauss-gilbreath-row155-extend-shannon-to-21-banks.md).

Each uniform 76-mask block has signed score -160. The total negative capacity of the distinct balanced pool is 9040. If a partial packing uses positive score P, a final packing of J full uniform blocks has
    160 J + P <= 9040.
Thus the *actual old 22-block seed*, with P=152, cannot be extended unchanged beyond floor((9040-152)/160)=55. Reaching the global ceiling56 requires P<=80. At least three old blocks would need modification: the two largest individual positive burdens sum to only 32+24=56, below the required reduction72. This is a resource obstruction not seen by just counting repeated masks.

Construction: repair positive-bearing blocks by legal affine square shifts, keeping the other blocks and all six replacement masks unavailable. For U=span(u,v), a square's shift δ is legal precisely when it annihilates every actual word difference w with w orthogonal to U. Compute this nullspace exactly, test all shifts outside U, and take those lowering the block's positive score (allow zero-cost changes to unlock later trades). The full Gram matrix stays unchanged. Keep an XOR-zero triple in each block and retain the distinguished replacement input 22407 in block0. Start with the 21-block seed and add the 22nd via two such shifts to remove its overlaps with the repaired seed.

The [new literal 22-bank seed](https://github.com/eliottcassidy2000/math/blob/27293833b5c1f794ccc9ba9da17a1589bb19ac8a/research/kaczynski-row155-22-low-capacity-waste-banks.json) now uses only **24 positive units**, down from 152. All 1672 masks are distinct; every block is balanced with all 190 pair distances exactly40. Every block retains a triple with XOR zero, so the four exact puncture classes are preserved. The original six reserved masks remain free. The +1 upgrade deleting mask22407 from block0 has distance41 after adding the five replacement reads, and its parity mask is still27704. The repaired inventory leaves 56 units of slack for extending this seed to the theoretical 56-block ceiling, rather than starting 72 units over budget. This does not yet assert a 56-block packing.

Direct replay on the linked JSON:
```js
const {coordinateWords:C,blocks:B,punctures:T}=require('./kaczynski-row155-22-low-capacity-waste-banks.json');
const par=x=>{let z=0;while(x){x&=x-1;z^=1}return z};
const [A,W,F,K]=[[2,3,4,5],[0,8],[1,11,12,15,16,17],[7,9]];
function score(m){const v=C.map(x=>par(x&m));const c=(X,Y)=>X.reduce((s,i)=>s+Y.reduce((t,j)=>t+(v[i]^v[j]),0),0);return -3*c(A,W)+c(A,F)+c(A,A)-2*c(A,K);}
const reserve=[18087,13515,30594,27084,22429,27704],seen=new Set(B.flat());
if(B.length!==22||seen.size!==1672||reserve.some(m=>seen.has(m)))throw Error('overlap');
if(B.flat().reduce((s,m)=>s+Math.max(0,score(m)),0)!==24)throw Error('positive score');
for(let k=0;k<B.length;k++){
 const b=B[k],t=T[k];
 if(b.length!==76||b.some(m=>C.reduce((s,x)=>s+par(x&m),0)!==10))throw Error('balance');
 if(t.length!==3||t.reduce((x,y)=>x^y,0)!==0||t.some(m=>!b.includes(m)))throw Error('triple');
 for(let i=0;i<20;i++)for(let j=0;j<i;j++)if(b.reduce((s,m)=>s+par(m&(C[i]^C[j])),0)!==40)throw Error('distance');
}
const U=B[0].filter(m=>m!==22407).concat(reserve.slice(0,5));
if(U.length!==80||U.reduce((s,m)=>s^m,0)!==27704)throw Error('upgrade');
for(let i=0;i<20;i++)for(let j=0;j<i;j++)if(U.reduce((s,m)=>s+par(m&(C[i]^C[j])),0)<41)throw Error('upgrade distance');
```

This is a natural marked-tensor accounting: local Gram-preserving gluing can change the positive and negative capacity separately even though their signed difference is fixed. The same mechanism corrects the spent-score obstruction without discarding the entire known packing. The finite proof does not imply infinite prime renewal.
