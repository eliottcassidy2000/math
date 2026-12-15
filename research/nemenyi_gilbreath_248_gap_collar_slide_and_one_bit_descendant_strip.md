# A sliding cut preserves the marked comparison on one side and erases it on the other

Use the actual [mixed collar](https://github.com/eliottcassidy2000/math/blob/f5721ae13a965d636f4e69a7094683abe542f00b/research/gilbreath-mixed-collar-height-bits-under-shared-gluing.md) near the 248 gap, with anchor rank k=10,655,463 at prime 191,913,031. Extend its depth-172 input to ending ranks k+40 through k+65. The genuine row is
```
24,22,24,24,0,2,0,2,4,6,4,4,0,0,0,2,2,2,0,2,0,0,2,2,0,0
```
Keep nonzero heights other than four exact. At every zero or four independently allow either 0 or 4 (the 8,192 alternatives are synthetic, not claimed prime realizations). Let a,b,c be the toggles at +44,+48,+50. The depth-189 row on the whole resulting strip, indexed by **starting** rank in the depth-172 input, is
```
start       40 41 42 43 44 45 46 47 48
height      2  0  2  H  2  0  2  0  2
H by a+2b+4c: 10,6,2,2,6,2,6,2
```
Thus the 19-input child starting at +43 is H−2. Slide one site left to +42: the parent roles reverse, from (H,2) to (2,H), so every marked verdict and the conditional a read transfer *exactly*. Slide one right to +44: the parents become (2,0), so the child is always two and the distinguishing read is no longer needed. Moving a cut is not the same as carrying forward a signed parent: its orientation changes on the left and its relevance disappears on the right.

## One shared bit across the downstream strip

One more fold gives the depth-190 row (2,2,H−2,H−2,2,2,2,2). At depth 191 the row is
```
0, |H−4|, 0, |H−4|, 0, 0, 0.
```
Here H=2 and H=6 now give the **same entire row**. Only H=10 gives height six rather than two. Therefore one transmitted bit, B=[H=10], suffices for **every** subsequent height inside this strip; exact recovery of the three-way parent height is unnecessary. It is necessary for any future summary reproducing the cap-four verdict at depth 191. This is a bit passed between already computed certificates, not one new XOR read of the seed: B is the NOR of three active toggles and has degree three. A raw XOR observer takes three reads in the worst case, though after c=1 or b=1 it stops with no read of a.

For B=1 the sites exceeding four at depths 191 through 196, indexed by starting rank offset, are respectively
```
{41,43}, {40,41,42,43}, {43}, {42,43}, {41}, {40,41}.
```
For B=0 none exceed four on those layers. At depth 197 the final apex of this 26-site packet is zero in either case: the last pair is equal. This is a local washout with shared exact magnitudes, not the global return depth 172 or a global cap proof. The replay independently regenerates the prime row locally and checks all 8,192 completions and every reported height.

```js
'use strict';

function fold(x) {return x.slice(1).map((v,i)=>Math.abs(v-x[i]));}
function primeTape(lo,hi) {
  const a=new Uint8Array(hi-lo+1);
  for(let p=2;p*p<=hi;p++){
    let test=true;for(let k=2;k*k<=p;k++)if(!(p%k)){test=false;break;}
    if(!test)continue;
    for(let v=Math.max(p*p,Math.ceil(lo/p)*p);v<=hi;v+=p)a[v-lo]=1;
  }
  return [...a.keys()].filter(i=>!a[i]).map(i=>i+lo);
}

const p=primeTape(191905000,191920000),k=p.indexOf(191913031);
let base=p.slice(k+40-172,k+66);for(let d=0;d<172;d++)base=fold(base);
const expect=[24,22,24,24,0,2,0,2,4,6,4,4,0,0,0,2,2,2,0,2,0,0,2,2,0,0];
if(base.join()!==expect.join())throw Error("fixture");
const I=base.flatMap((v,j)=>v===0||v===4?[j]:[]),L=[10,6,2,2,6,2,6,2];
const hotStarts=[[41,43],[40,41,42,43],[43],[42,43],[41],[40,41],[]];
const cool=[[0,2,0,2,0,0,0],[2,2,2,2,0,0],[0,0,0,2,0],[0,0,2,2],[0,2,0],[2,2],[0]];
for(let mask=0;mask<2**I.length;mask++){
 let row=base.map((v,i)=>I.includes(i)&&((mask>>I.indexOf(i))&1)?4-v:v);
 const bit=i=>(mask>>I.indexOf(i-40))&1;
 const q=bit(44)+2*bit(48)+4*bit(50),h=L[q];
 for(let d=1;d<=25;d++){
  row=fold(row);
  if(d===17&&row.join()!==[2,0,2,h,2,0,2,0,2].join())throw Error("fold17");
  if(d===18&&row.join()!==[2,2,h-2,h-2,2,2,2,2].join())throw Error("fold18");
  if(d>=19){
   const u=d-19,expected=cool[u].map((v,i)=>q===0&&hotStarts[u].includes(40+i)?6:v);
   if(row.join()!==expected.join())throw Error("suffix");
  }
 }
}
console.log({completions:2**I.length,depth17:L,capReturn:197});

```
