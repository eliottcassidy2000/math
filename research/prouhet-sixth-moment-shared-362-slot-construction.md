# A disjoint 362-slot realization at the sharp sixth-moment mark budget

The [142-mark construction](prouhet-sixth-moment-exact-142-mark-universal-library.md) makes the 14-mark ideal switch and the 128-mark parity switch simultaneously writable in **362** slots. It sharpens the separate-window sizing and is shorter than the parity stencil of [the independent Riemann calculation](riemann-prouhet-sharp-sixth-moment-142-mark-library.md). It is optimal among partners made from step 1 and six distinct prime steps with this fixed ideal stencil; it does not claim a global minimum, and the alternate 142-mark construction in [the erasure note](prouhet-sharp-sixth-moment-switches-with-prime-field-resultants.md) is a separate useful option.

The ideal stencil has sites {0,1,13,18,27,38,44,58,64,75,84,89,101,102}. Leave the parity stencil with steps (1,23,31,41,47,103,107) on [0,353] and translate the ideal stencil by −8. The supports are disjoint and their common enclosing interval is [−8,353], giving 362 slots. The reflected placement puts the ideal stencil at 259. Translating everything by 8 gives a nonnegative window.

The lower bound can use an intentionally overlarge candidate bank. A step s is forbidden if some p and b have both divided responses zero modulo p. The witnesses below forbid 2 through 19 (among primes). For a putative span ≤361, the largest step is then at most 361−1−(23+29+31+37+41)=199, even before excluding any further primes. Keep **every** prime step up to 199 without a listed rejecting witness (even if it might fail in some other way). The scan finds exactly two reflected placements. Thus there is no need to factor the resultants for all nonwinning candidates.

```js
const P=[0,1,13,18,27,38,44,58,64,75,84,89,101,102];
const bad=[[2,2,1],[3,3,1],[5,5,1],[7,7,1],[11,11,1],[13,13,1],[17,17,1],[19,19,1],[29,59,22],[37,149,127],[61,4271,2269],[67,5227,4935],[71,569,565],[73,8761,543],[83,167,64],[113,48817,15379],[127,509,483],[151,1511,96],[157,5653,4201],[167,135271,45457],[173,347,267],[181,2897,803]];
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
if(JSON.stringify(win)!==JSON.stringify([[353,[1,23,31,41,47,103,107],-8],[353,[1,23,31,41,47,103,107],259]]))throw Error(JSON.stringify(win));
```
