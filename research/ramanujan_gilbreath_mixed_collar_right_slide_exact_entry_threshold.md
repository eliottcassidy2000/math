# Right-sliding the mixed collar: the exact boundary at incoming height 26

On the [shared 248-gap collar](https://github.com/eliottcassidy2000/math/blob/f5721ae13a965d636f4e69a7094683abe542f00b/research/gilbreath-mixed-collar-height-bits-under-shared-gluing.md), left-sliding the width-19 cut swaps its parent heights (H,2) to (2,H), with the same physical marks. Right-sliding on the real row gives constant parents (2,0) and needs no mark, matching the [finite slide replay](https://github.com/eliottcassidy2000/math/blob/b652a45fc7ce70f27dfb53b4ab8de3d7722c2a10/research/nemenyi_gilbreath_248_gap_collar_slide_and_one_bit_descendant_strip.md).

Here is the exact continuation of **the right-slid cut** under a synthetic even replacement x for the newly entering rank k+62. The actual x is 2. After the slide, the old three bits at k+44,+48,+50 never determine anything about the new child: for a fixed x the only possible active marks are u,v at k+60,k+61, respectively. Retain the same synthetic 0/4 choices on the shared row, with the other heights exact.

For x≤22 the child is x mod 4. For x=24,26,28,30,32 its four values in order u+2v are:
```
24     4  0  0  0
26     6  2  2  2
28     8  4  0  4
30    10  6  2  6
32    12  8  4  8
```
For every x≥28 the formula is x minus respectively 20,24,28,24. Hence exactly at x=26,28,30,32 the cap-four decision needs two adaptive XOR reads, and outside those four x it needs none. For the nonconstant cases its safe or unsafe set is a singleton in the two newly active bits; a single affine bit cannot decide it. In particular changing k+60 from 0 to 4 at x=26 changes 6 to 2 while every old mark and old output stays identical. This is distinct from simply extending the old collar without dropping its leftmost 24.

## Boundary-word proof and replay

For a width-18 retained prefix x0,...,x17, record the rightmost value after 0,1,...,17 folds. Appending a new coordinate applies successive maps z↦|z−t| at exactly those named tolls t; the parent on the old prefix is unaffected by the append. On the 2,048 overlapping completions, the first two tolls are one of (0,0),(0,4),(4,4),(4,0), selected by u+2v. The remaining tolls are all identical with ten 2s and six zeros. This proves the finite table and the exact tail: at or above the total toll sum no reversal is possible.

~~~js
const L=191900000,H=191930000,s=new Uint8Array(H-L+1),P=[];
for(let q=2;q*q<=H;q++)if(!P.some(p=>q%p===0)){
 P.push(q);
 for(let j=Math.max(q*q,Math.ceil(L/q)*q);j<=H;j+=q)s[j-L]=1;
}
const p=[];for(let j=L;j<=H;j++)if(!s[j-L])p.push(j);
const k=p.indexOf(191913031);
function fold(a){return a.slice(1).map((x,i)=>Math.abs(x-a[i]));}
let base=p.slice(k+42-172,k+63);
for(let d=0;d<172;d++)base=fold(base);
const shown=[24,24,0,2,0,2,4,6,4,4,0,0,0,2,2,2,0,2,0,0,2];
if(base.join()!==shown.join())throw Error('prime row');
const patch=base.slice(2,-1);
const I=patch.flatMap((v,i)=>v===0||v===4?[i]:[]);
const first=[[0,0],[0,4],[4,4],[4,0]];
const tail=[2,2,2,0,2,0,0,0,2,2,0,2,2,0,2,2];
for(let m=0;m<1<<I.length;m++){
 let a=patch.slice();
 I.forEach((i,j)=>{if(m>>j&1)a[i]=4-a[i];});
 const state=a[16]/4+2*(a[17]/4),t=[];
 while(a.length){t.push(a.at(-1));a=fold(a);}
 if(t.join()!==[...first[state],...tail].join())throw Error(m);
}
~~~

This prices a local decision on a supplied family. It is not a constraint on future prime gaps or an infinite wall certificate.
