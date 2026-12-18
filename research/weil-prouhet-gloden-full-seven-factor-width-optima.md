# Gloden's width bounds remain sharp without requiring prime steps or step 1

For the fixed 14-mark Gloden switch, consider any partner of the form Π(1−z^s) with **seven arbitrary positive integer steps** and 128 distinct subset sums. The least shared width is **348**, and the least width with disjoint writable supports is **362**. These are sharp within this entire product-partner class, not for other ideal switches or non-product parity switches. [Fermat's different ideal switch](https://github.com/eliottcassidy2000/math/blob/955294e91d53ee377ac57e5f88d59de3ad97aafe/research/fermat-prouhet-sixth-moment-compact-overlap-and-writable-banks.md) is already narrower.

[Hadamard's disjoint-width census](https://github.com/eliottcassidy2000/math/blob/0132c13b3bb40ff233126c9bb53566f7de285a8f/research/prouhet-sixth-moment-shared-362-slot-construction.md) assumed step 1 and six prime steps. If a prime q has a bad-radix witness for the small Gloden quotient and [q]_b, then any multiple s of q is forbidden, since [q]_b divides [s]_b at every integer b. In particular every prime up through 19 is forbidden, so any composite admissible step is at least 23²=529, already beyond the claimed width. Repeated steps collide at their singleton subset sums. Thus only two possibilities remain for a candidate of span at most 361: step 1 and six distinct primes, or seven distinct primes with no step 1. Both use only primes ≤199 (in the first case subtract the five smallest remaining primes and 1; in the second subtract six smallest primes).

The replay retains **every** prime up to 199 not explicitly ruled out by a valid witness, even if not certified good. The branch with no 1 has no disjoint realization at or below 362 and no shared realization at or below 348. The other branch has only the two reflected disjoint placements at width 362. Adding the explicit witness (step 149, prime 296213, radix 190590) leaves just one shared support at width 348. Without the order-149 witness a 336-slot false candidate would survive this intentionally generous search.

The winners are the already certified [348-slot shared and 362-slot disjoint constructions](https://github.com/eliottcassidy2000/math/blob/7560860725fb50c5abe98d7bbc69a97fb518bcd9/research/prouhet-degree-six-sharp-142-mark-library.md). This extends the scope of the lower bound rather than introducing a smaller width. It uses three recurring archive ideas: the [prime-field distinction](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/prouhet-prime-field-resultants-and-switch-erasure-budget.md) to veto evaluated radices, [sparse annihilator divisibility](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/sparse-carry-annihilators-and-prime-tuple-deletion.md) to propagate an exclusion, and the [literal anchor rule](https://github.com/eliottcassidy2000/math/blob/f8e724e81c736e66fdaa0f478de5d1efddb76ab1/research/prouhet-literal-gcd-erasure-anchor-congestion.md) to keep ordinary placement separate from the erased case.

```js
const P=[0,1,13,18,27,38,44,58,64,75,84,89,101,102];
const bad=[[2,2,1],[3,3,1],[5,5,1],[7,7,1],[11,11,1],[13,13,1],[17,17,1],[19,19,1],[29,59,22],[37,149,127],[61,4271,2269],[67,5227,4935],[71,569,565],[73,8761,543],[83,167,64],[113,48817,15379],[127,509,483],[151,1511,96],[157,5653,4201],[167,135271,45457],[173,347,267],[181,2897,803]];
bad.push([149,296213,190590]);
const prime=x=>x>=2&&Array.from({length:Math.floor(Math.sqrt(x))-1},(_,j)=>j+2).every(d=>x%d!==0);
const q=Array(103).fill(0n);
for(const a of [-50,-38,-13,-7,24,33,51]){q[51+a]++;q[51-a]--;}
for(let d=0;d<7;d++){let b=q.pop();for(let k=q.length-1;k>=0;k--){const c=q[k];q[k]=b;b+=c;}if(b)throw Error("quotient");}
for(const [s,p,b] of bad){
 if(!prime(s)||!prime(p))throw Error("prime");
 let j=0,u=1,F=0;for(let i=0;i<s;i++){j=(j+u)%p;u=u*b%p;}
 for(let i=q.length-1;i>=0;i--)F=(F*b+Number(q[i]))%p;
 if(j||F)throw Error("witness");
}
const B=Array.from({length:198},(_,i)=>i+2).filter(s=>prime(s)&&!bad.some(row=>row[0]===s));
const win=[];
function f(v,i,w,S){
 if(v.length===7){
  for(let h=w-361;h<=259;h++)
   if(Math.max(w,h+102)-Math.min(0,h)<362 && P.every(x=>!S.has(x+h)))
    win.push([w,v,h]);
  return;
 }
 for(let j=i;j<B.length&&w+B[j]<=361;j++){
  const b=B[j],T=[...S].map(x=>x+b);
  if(T.every(x=>!S.has(x)))f([...v,b],j+1,w+b,new Set([...S,...T]));
 }
}
f([1],0,1,new Set([0,1]));
const withOne=win.slice();win.length=0;
f([],0,0,new Set([0]));const withoutOne=win.slice();const compact=[];
function pack(V,j,sum,T){
 if(V.length===7){compact.push([sum,V]);return;}
 for(let i=j;i<B.length;i++){const b=B[i];if(sum+b*(7-V.length)>347)break;const U=[...T].map(x=>x+b);if(U.every(x=>!T.has(x)))pack([...V,b],i+1,sum+b,new Set([...T,...U]));}
}
pack([1],0,1,new Set([0,1]));pack([],0,0,new Set([0]));
const L=[353,[1,23,31,41,47,103,107],-8],R=[353,L[1],259];
if(JSON.stringify(compact)!==JSON.stringify([[347,[1,23,41,43,47,53,139]]])||
 JSON.stringify(withOne)!==JSON.stringify([L,R])||withoutOne.length)throw "layouts";
```
