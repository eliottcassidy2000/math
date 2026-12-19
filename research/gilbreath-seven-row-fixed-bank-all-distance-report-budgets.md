# Exact Gilbreath startup reporting cost at every separation distance

For the fixed eight physical addresses above the supplied seven off-wall rows, **both** existing arithmetic checks have the same optimal linear report count at every required Hamming separation d≥1:

    N(d) = sum_{i=0}^4 ceil(d/2^i) + 1_{3 <= d <= 6}.

The two models are the [clean eight-predicate wheel](https://github.com/eliottcassidy2000/math/blob/21bd94695ddc5e1034198bbb6dcac2cf01c82ad9/research/gilbreath-seven-row-eight-wheel-five-report-exact-splices.md) and the [five-site bank allowing one missing primality check](https://github.com/eliottcassidy2000/math/blob/00b7754e1d73674c01983923057006a5248f39bf/research/cauchy-gilbreath-seven-rows-eight-bit-packet-exact-rank.md). This extends the [previous six-distance ladder](https://github.com/eliottcassidy2000/math/blob/189f1fbbafb4c2741f2617c95a9dc95c80ea2851/research/riemann-gilbreath-seven-row-eight-address-distance-ladder.md) to all d. The quoted arithmetic source is fixed; during transmission up to e erasures and t wrong reports are covered by d≥e+2t+1. These are transmission budgets, not physical-read savings.

## Why the observer reduces to dimension five

The five-primality-site bank contains the full nonzero flat with basis 1,4,8,48,128. In the clean wheel, the splice-verified bad discrepancies contain four five-dimensional subspaces; one has basis **4,24,40,64,128**. Any legitimate reporting map restricts injectively to either such subspace, and there it has minimum distance at least d. Conversely each model already has a valid five-report clean map. Composing it with a binary linear code of dimension five and distance d gives the matching upper reduction. Thus the observer optimum equals the classical minimum length for that code, independently of how many other bad masks are present.

## Explicit constructions for all d

Use the Griesmer lower bound and the strict Logačev improvement for 3≤d≤2^(5−2)−2=6, as recorded in [Theorems 1.1 and 1.4 of the Eindhoven coding paper](https://pure.tue.nl/ws/portalfiles/portal/1760600/252962.pdf). The short generators at d=3,5 come from the linked earlier ladder; parity supplies d=2,4,6. For d=8 use the 16 vectors in an affine hyperplane not containing zero and puncture one for d=7. For d=10 start with the 31 nonzero five-bit columns and delete the nonzero vectors of disjoint linear spaces of dimensions 3 and 2. For d=12 delete a 3-space; for d=14 a 2-space. The odd distances immediately below these follow by puncturing one column. Distances 15 and 16 use the punctured and full simplex block.

For d≥17 put s=ceil(d/16) and q=16s−d. Begin with s simplex blocks of all 31 nonzero columns. A set bit 2^(u−1) of q is implemented by deleting the nonzero columns of a u-dimensional linear space from one block; every nonzero message loses at most 2^(u−1) reports there. Use dimensions **4 and 1 in block one** and **3 and 2 in block two**, on disjoint coordinate factors within each block, omitting dimensions whose q-bit is not set. This always fits because q≤15 and s≥2. The length is 31s minus the sum of the deleted (2^u−1), exactly the Griesmer sum. This is the classical Solomon–Stiffler deletion principle applied to the finite observer, not a new code-family claim.

For d=1…24 the budgets are `5, 6, 9, 10, 13, 14, 15, 16, 20, 21, 23, 24, 27, 28, 30, 31, 36, 37, 39, 40, 43, 44, 46, 47`. They rise by exactly 31 on adding 16 once d≥7. The finite certificate still does not settle Gilbreath's conjecture.

```js
const flat=[0,4,24,28,40,44,48,52,64,68,88,92,104,108,112,116,128,132,152,156,168,172,176,180,192,196,216,220,232,236,240,244],bad=new Set([1,48,16,49,17,28,12,60,44,8,24,40,56,61,57,25,29,140,156,172,188,152,184,136,168,185,41,9,42,26,58,128,176,144,160,177,200,216,232,248,212,244,196,228,249,194,242,210,246,132,180,148,164,32,134,166,150,182,179,130,146,178,162,153,145,157,66,98,82,114,115,65,112,113,76,108,92,124,88,120,72,104,121,81,106,90,122,89,64,80,105,73,68,69,116,84,93,2,34,18,50,51,4,52,20,192,240,208,204,220,252,236,5]),R=[7,11,16,96,128];
if(flat.slice(1).some(v=>!bad.has(v)))throw Error("missing clean flat");
const check=(()=>{
const G=d=>[1,2,4,8,16].reduce((s,n)=>s+Math.ceil(d/n),0);
const wt=x=>{let c=0;for(;x;x&=x-1)c++;return c;};const par=x=>wt(x)&1;
const S=Array.from({length:31},(_,i)=>i+1),basis=[1,2,4,8,16];
function block(ds){
 let a=0;const ex=new Set();
 for(const u of ds){if(a+u>5)throw Error("bad packing");for(let x=1;x<(1<<u);x++)ex.add(x<<a);a+=u;}
 return S.filter(x=>!ex.has(x));
}
const c3=basis.concat(Array.from({length:4},(_,j)=>[3,5,6,7,9].reduce((m,x,i)=>m|(((x>>j)&1)<<i),0)));
const c5=[20,6,5,9,16,12,27,8,23,22,26,24,25];
function get(d){
 if(d<7){
  const a=d<3?basis:d<5?c3:c5;
  return d&1?a:[...a,a.reduce((x,y)=>x^y,0)];
 }
 if(d<=8){const a=S.filter(x=>x>=16);return d===8?a:a.slice(1);}
 if(d<=14){
  const a=block(d<=10?[3,2]:d<=12?[3]:[2]);
  return d&1?a.slice(1):a;
 }
 if(d<=16)return d===16?S:S.slice(1);
 const s=Math.ceil(d/16),q=16*s-d;
 const A=[4,1].filter(u=>q&(1<<(u-1))),B=[3,2].filter(u=>q&(1<<(u-1)));
 return block(A).concat(block(B),Array.from({length:s-2},()=>S).flat());
}
for(let d=1;d<=192;d++){
 const a=get(d),w=Math.min(...S.map(x=>a.reduce((t,v)=>t+par(x&v),0)));
 if(a.length!==G(d)+ +(d>=3&&d<=6)||w<d)throw Error([d,a.length,w]);
}
return Array.from({length:24},(_,i)=>get(i+1).length);
})();
const odd=x=>x.toString(2).split("1").length%2===0;
if([...bad].some(x=>!R.some(y=>odd(x&y))))throw Error("invalid clean packet");
console.log(check);
```
