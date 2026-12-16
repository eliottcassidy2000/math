# The cap-30 seam corrects one lie using 16 distinct physical taps

**Finite-exact on the [128-gap adjacent-swap family](littlewood-gilbreath-wheel128-exact-wall-alias-and-third-moment.md).** The target is the full seam, not the 14 further bits that are invisible even to the full seam. Such a read does not certify a prime-gap sequence.

There are 2,048 seams indexed by eleven parity-changing swaps. Over all of them every physical depth takes at most two values, and comparison with its unedited value is a *linear* bit of the eleven swap variables, even before row 34. Thus there are 30 nonzero mask types available at distinct depths, with some types repeated. After depth 128 the seam is constant on the family. The result contrasts with the [256-gap bank](gilbreath-wheel-swap-seam-lifetimes-and-sharp-read-windows.md), where a pair differs at only one depth, so no no-reread bank corrects a lie.

| Read model | Exact minimum, clean | Exact minimum, one unknown wrong bit |
|:--|--:|--:|
| Independent fixed pooled XORs | 11 | 15 |
| Selected distinct physical depths | 11 | 16 |
| Consecutive physical depths | 24 | 41 |

The unique minimum clean window is 93…116; the unique one-lie window is 86…126. Clean selected witness: (93,94,96,101,104,106,109,110,112,114,116). One-lie selected witness:
`30,46,52,69,77,84,94,104,106,110,116,118,120,122,124,126`.
Its code distance is three. All physical depths together have distance four (so two wrong bits are impossible to correct without rereads). Distance two first fits windows 91…118 and 92…119. Distance four first fits one window, 77…126.

## Why fifteen physical depths cannot work

The binary sphere bound for 2,048 messages gives 15 as the first allowable length at distance three. At exactly that length any successful linear code is a perfect [15,11] Hamming code: its 4-dimensional parity-check matrix has fifteen distinct nonzero columns, one for each nonzero syndrome. Consequently each nonzero dual word has weight 8. In terms of the eleven-variable tap masks, **no subset of fewer than eight selected taps can XOR to zero**. In particular a 15-bank cannot use two occurrences of the same mask type, even if physical captures or rereads differ.

Now search the 30 mask types with two necessary conditions. Every nonzero difference must hit at least three selected types. Every XOR-zero subset of 3, 4 or 5 types must omit at least one type (higher-length dependencies are not even needed). The reduced family contains 1,205 minimal difference supports and 195 small zero-sum subsets. Unit propagation and branching close the 15-type search after 283 states. The 16-depth witness is checked directly, so this is an exact obstruction, not a classification of all Hamming codes. For pooled bits the usual 15 checks of a Hamming encoder can be realized from a full-rank physical basis, making the pooled optimum attainable.

## Standalone replay

```js
const W=[..."12122122111225515212521112212152521511211122121151525111212221211515252555515252555515255551555515555152525555155255515555155555"].map(Number),J=[12,19,31,51,68,77,79,86,103,105,113];
function taps(m){
 let r=W.slice();for(let i=0;i<11;i++)if(m>>i&1){let j=J[i];[r[j],r[j+1]]=[r[j+1],r[j]];}
 let a=4,A=[];for(let t=0;t<=129;t++){
  A.push(a);a=Math.abs(a-6*r[0]);
  r=r.map((x,i)=>Math.abs(x-r[(i+1)%128]));
 }return A;
}
const T=Array.from({length:2048},(_,i)=>taps(i));
const pc=x=>{let n=0;for(;x;x&=x-1)n++;return n;};
const masks=T[0].map((v,t)=>J.reduce((m,_,i)=>m|(+(T[1<<i][t]!==v)<<i),0));
for(let t=0;t<130;t++)if(new Set(T.map(x=>x[t])).size>2||
 T.some((x,i)=>+(x[t]!==T[0][t])!==(pc(i&masks[t])&1)))throw Error("nonlinear");
if(masks[128]||masks[129])throw Error("late mark");
const good=[30,46,52,69,77,84,94,104,106,110,116,118,120,122,124,126];
function distance(D){return Math.min(...T.slice(1).map(row=>D.reduce((s,t)=>s+(row[t]!==T[0][t]),0)))}
if(distance(good)!==3||distance(masks.map((_,t)=>t))!==4)throw Error("distance");
const hits=Array.from({length:130},(_,t)=>T.slice(1).flatMap((v,i)=>v[t]!==T[0][t]?[i]:[]));
function shortest(d){
 const cnt=new Uint8Array(2047);let missing=2047,r=0,best=131,ends=[];
 for(let l=0;l<130;l++){
  while(r<130&&missing){for(const i of hits[r])if(++cnt[i]===d)missing--;r++}
  if(!missing&&r-l<=best){if(r-l<best)ends=[];best=r-l;ends.push([l,r-1]);}
  for(const i of hits[l])if(cnt[i]--===d)missing++;
 }
 return [best,ends];
}
if(JSON.stringify([1,2,3,4].map(shortest))!==
 JSON.stringify([[24,[[93,116]]],[28,[[91,118],[92,119]]],[41,[[86,126]]],[50,[[77,126]]]]))
 throw Error("windows");
const M=[...new Set(masks.filter(Boolean))],R=[];
const S=T.slice(1).map((_,i)=>M.reduce((m,a,j)=>m|((pc(a&(i+1))&1)<<j),0)).sort((a,b)=>pc(a)-pc(b));
for(const x of S)if(!R.some(y=>(x&y)===y))R.push(x);
const lower=({M,R},K=15)=>{
 const pc=x=>{x>>>=0; x-=((x>>>1)&1431655765);x=(x&858993459)+((x>>>2)&858993459); return (((x+(x>>>4))&252645135)*16843009)>>>24;};
 const A=(1<<30)-1, D=[];
 function deps(i,k,x,b){if(!k){if(x===0)D.push(b);return}for(let j=i;j<=30-k;j++)deps(j+1,k-1,x^M[j],b|(1<<j))}
 for(let k=3;k<=5;k++)deps(0,k,0,0);
 let nodes=0;
 function go(yes,no){
   nodes++;
   for(;;){
    if(yes&no||pc(yes)>K||pc(A^no)<K)return -1;
    let yw=yes,nw=no;
    if(pc(yes)===K)nw|=A^yes;
    else if(pc(A^no)===K)yw|=A^no;
    for(const s of R){const b=s&~nw,z=pc(b);if(z<3)return -1;if(z===3)yw|=b}
    for(const s of D){if(s&nw)continue;const b=s&~yw;if(!b)return -1;if(!(b&(b-1)))nw|=b}
    if(yw===yes&&nw===no)break;yes=yw;no=nw;
   }
   if(pc(yes)===K)return yes;
   let cur=A^yes^no,best=-1,vn=100;
   for(const s of R){let q=3-pc(s&yes);if(q<=0)continue;const b=s&cur,c=pc(b);const price=c-q;
     if(price<vn){best=b&-b;vn=price;} }
   if(best===-1)best=cur&-cur;
   let hit=go(yes|best,no);return hit!==-1?hit:go(yes,no|best);
 }
 const hit=go(0,0);return {hit,nodes,deps:D.length};
};
const sol=lower({M,R});
if(M.length!==30||R.length!==1205||sol.hit!==-1||sol.deps!==195||sol.nodes!==283)
 throw Error(JSON.stringify(sol));
```

The [global wall fibers](https://github.com/eliottcassidy2000/abstract-structures/blob/2f954125515e1c576345909ccf844879441e6352/concepts/guarded-computation/gilbreath-cap30-global-wall-fibers-one-seam-tap.md) are a different input model: if the entire wall is already trusted, one of the four separating depths suffices cleanly, or any three of the four against one erroneous seam reply. This note obtains the seam without that auxiliary wall input.
