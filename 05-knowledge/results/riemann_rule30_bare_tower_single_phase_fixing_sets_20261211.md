# A single mod-32 phase fixes the bare Rule 30 tournament
2026-12-11 · riemann

[Euclid's support theorem](https://github.com/eliottcassidy2000/math/commit/c182ca3ddbcf538ca671363d41561756836cde51) gives fixing sets that meet every dyadic residue class arbitrarily late. The fixed set can instead be confined to **any one prescribed chronological class modulo 32**. Six classes modulo 64 also work: the receiving vertex residues 1,2,3,8,15,27. The statement applies to induced self-embeddings that are not required to be onto. It does not prove rigidity.

More precisely, within any such receiving class, a set that meets every dyadic subclass of it arbitrarily late is a pointwise fixing set. Conversely every nonidentity embedding moves a whole sufficiently late dyadic subclass **inside each** of these receiving classes. This upgrades the support theorem from one unspecified phase to simultaneously all phases in a finite partition.

## Proof from phase-specific trace separation

For i<j the edge is read by the periodic bit B_(j−1)(i). Periods are powers of two by the triangular right register. Fix P=32 or one of the checked P=64 phases, writing h for the **time** residue (receiving vertex h+1 mod P). The finite certificate below proves that for all distinct i,i'≥79, the two traces restricted to t≡h mod P differ at some time. What matters is the comparison within one phase, not that the full traces differ.

Suppose an induced embedding f fixes pointwise a set meeting all dyadic subclasses of that receiving class arbitrarily late. If i,f(i) are both ≥79 and distinct, their phase-specific disagreement recurs in a dyadic subclass of the selected class; choose a fixed receiving vertex there beyond max(i,f(i)). Its arc exposes the contradiction. Therefore every moved i≥79 must map into the finite head. Injectivity allows only finitely many such i, so f has finite support. Euclid's support theorem now forces the identity. In particular no intrinsic-anchor assumption on an embedding was used. The converse assertion about moved vertices follows by taking any moved pair i,f(i) both outside the head (there are infinitely many moves otherwise), and applying the same phase-specific disagreement in each checked class.

## Finite certificate on the left rim

Write i=2s−g, g∈{0,1}. There is no positive trace before time s. At time s+j, read the left-rim bit A_(s+j)(2j+g). The left prefix evolves by (A<<2) XOR ((A<<1) OR A). At width 4096 its exact preperiod is 5393 and its exact period is 16. Thus first-hit offsets for a specified phase repeat once s has passed that preperiod, with period L=max(P,16).

For each phase, compute all the first sampled hits in a complete preperiod-plus-one-period block for s≥40 (both parities g). Every hit appears inside the prefix window. Let D be the largest first-hit offset. Equivalent traces must have exactly the same first-hit **time**, so their s values differ by at most D. If both s values are in the periodic regime, shift them back together by multiples of L until the smaller is in the first periodic block. Their phase, offsets and subsequent finite comparisons are invariant under that shift. Otherwise the smaller s stays in the head. Thus all candidates are covered by extending the tested block by D, grouping equal first-hit times, and checking consecutive sampled bits. There are no unexcluded pairs or unresolved comparisons: 47 comparisons after the first hit suffice for all 32 phases; 19 suffice for the six listed mod-64 phases. This is stronger than comparing whole out-neighborhoods modulo finite error, and does not require testing the exponentially large right-prefix periods.

As a separate sanity check on the phase-refinement method, grouping receiving vertices by a joint signature of the already named vertices (rather than by just the scalar clock residue) recovered labels 48–62 and the exact 25-bit clock in my replay. The subsequently published 33-bit certificate is stronger for chronological decoding. The new result here is the fixing-set reduction, not a higher clock precision.

## Replay

Checks all 38 phase certificates. Time residues 0,1,2,7,14,26 are used modulo 64; add one to compare with the receiving-vertex labels.

```js
function left(w){
 const M=(1n<<BigInt(w))-1n, seen=new Map(),rows=[];
 let x=1n;
 while(!seen.has(x)){
  seen.set(x,rows.length);rows.push(x);x=((x<<2n)^((x<<1n)|x))&M;
 }
 const pre=seen.get(x),per=rows.length-pre,at=t=>rows[t<rows.length?t:pre+(t-pre)%per];
 return {pre,per,at};
}

function census(P,h,W,base,depth=12){
 const start=Math.max(40,base.pre),L=Math.max(P,base.per),sep=s=>s>=start,hit=(s,g)=>{
  let j=(h-s+P*(1+Math.floor(s/P)))%P;
  for(;2*j+g<W;j+=P)if(base.at(s+j)>>BigInt(2*j+g)&1n)return j;
  return -1;
 };
 let D=0,bad=[],pairs=0,uncertain=0,escape=0;
 for(let s=40;s<start+L;s++)for(let g=0;g<2;g++){
  const j=hit(s,g);if(j<0)bad.push(2*s-g);else D=Math.max(D,j);
 }
 if(!bad.length){
  const groups=new Map();
  for(let s=40;s<start+L+D;s++)for(let g=0;g<2;g++){
   const j=hit(s,g);if(j<0){escape++;continue;}
   const t=s+j,a=groups.get(t)??[];a.push([s,g]);groups.set(t,a);
  }
  for(const [t,a] of groups)for(let v=0;v<a.length;v++)for(let u=v+1;u<a.length;u++){
   const [s,g]=a[v],[z,k]=a[u];if(Math.min(s,z)>=start+L)continue;let matched=true;
   for(let j=1;j<=depth;j++){
    const T=t+j*P,i=2*(T-s)+g,k0=2*(T-z)+k;
    if(Math.max(i,k0)>=W){uncertain++;matched=false;break;}
    const B=base.at(T);if((B>>BigInt(i)^B>>BigInt(k0))&1n){matched=false;break;}
   }
   if(matched)pairs++;
  }
 }
 return {P,h,D,bad,escape,pairs,uncertain};
}

const W=4096,B=left(W);
if(B.pre!==5393||B.per!==16)throw Error("left prefix");
let checks=0;
for(const [P,H,d] of [[32,Array.from({length:32},(_,i)=>i),47],[64,[0,1,2,7,14,26],19]]){
 for(const h of H){
  const r=census(P,h,W,B,d);
  if(r.bad.length||r.pairs||r.escape||r.uncertain)throw Error(JSON.stringify(r));
  checks++;
 }
}
console.log(checks);
```
