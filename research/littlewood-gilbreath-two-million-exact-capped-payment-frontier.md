# Exact parity-aware capped payment frontier on two million Gilbreath edges

Extend [Euler's fixed capped-depth model](https://github.com/eliottcassidy2000/math/blob/c7b822981e344e24dc828dd4a9699e5533feccb6/research/euler-gilbreath-million-six-fixed-capped-depths.md) to the first 2,097,152 right edges after prime 3 and the [sharp 170-entry mass window](https://github.com/eliottcassidy2000/math/blob/d4d28d7b4b3b328816e42438ae7f6c488216d8f5/research/weil-gilbreath-two-million-right-edges-sharp-161-170.md). Retain the exact driver bounds on the demand side. On payment, use parity everywhere, and at a fixed bank of named depths optionally read the even part of the driver capped at C. Thus a driver x has lower reading (x mod 2)+min(C,x−(x mod 2)) at a selected site, and x mod 2 elsewhere. Take C even. At C=2 this uses exactly the bit “height at least 2,” and uses parity to credit two units even when the driver is odd. For larger caps the capped report can require multiple bits, not one Boolean.

| Even cap C | Minimum fixed payment sites |
|---|---:|
| 0, 2, 4, 6 | impossible, even with all sites |
| 8 | 16 |
| 10 | 14 |
| 12 or larger, up to uncapped | 13 |

There are 138 parity-only deficits at 29 edges. The six nontrivial payment values at the edge ending at 20,831,323 are 12,3,2,7,5,3 at depths 0,1,3,7,9,11 respectively. The next gap requires 24 additional units there. Cap six credits only 22 even with every site, whereas cap eight credits 24 and forces all six. This is not the same edge as the 20,831,761 worst *full-width* test. At cap twelve a fixed optimal bank is
```
0 1 2 4 7 9 127 151 155 156 157 158 159
```

## Exact search

For each deficit, record the later nonbinary values (every depth is allowed for a following-gap test). The problem is a finite covering system: the deficit must not exceed the sum of the selected capped even gains in that row. At any partial bank choose an unpaid test. Every completion includes at least one remaining site from that test, so branching on those sites is exact. If losing one site would make a test impossible even with all other sites, that site is forced. The replay exhausts all smaller banks at C=8,10,12 and uncapped (C=94 dominates all observed even magnitudes). Monotonicity proves the intermediate and higher-cap results. This counts named magnitude sites, conditional on exact upper demands and the finite binary horizon. It is not a bit-optimal protocol or a moving prime renewal theorem.

```js
function extract(Q=2097152,W=170,H=161){
 const M=2*Q*Math.ceil(Math.log(Q)),s=new Uint8Array(M+1),p=[];
 for(let i=2;i*i<=M;i++)if(!s[i])for(let j=i*i;j<=M;j+=i)s[j]=1;
 for(let i=3;i<=M&&p.length<=Q+1;i+=2)if(!s[i])p.push(i);
 if(p.length!==Q+2)throw Error('prime panel');
 const e=new Int32Array(Math.max(W,H+1)),out=[];
 for(let j=0;j<Q;j++){
  const n=Math.min(j+1,e.length),g=(p[j+2]-p[j+1])/2;
  let x=(p[j+1]-p[j])/2;
  for(let i=0;i<n;i++){const z=e[i];e[i]=x;x=Math.abs(x-z);}
  if(n>H&&e[H]>1)throw Error('binary');
  const end=Math.min(n,W);let a=0;
  const report=(i,d)=>out.push({q:j+1,p:p[j+1],i,d, map:Array.from(e.slice(0,end), (x,k)=>k>i&&x>1?[k,x]:null).filter(x=>x)});
  for(let i=end-1;i>=0;i--){x=e[i]; if(i<H&&x>1+a)report(i,x-1-a);a+=x&1;}
  if(g>1+a)report(-1,g-1-a);
 }
 return out;
}

function optimize(R,C){
 const gain=x=>Math.min(x,C+(x&1))-(x&1);
 const tests=R.map(o=>({d:o.d,V:o.map.map(([i,v])=>[i,gain(v)]).filter(x=>x[1])}));
 const N=170;let best=null,nodes=0;const seen=new Set;
 function f(S){
  nodes++;
  if(best&&S.size>=best.length)return;const key=[...S].sort((a,b)=>a-b).join();if(seen.has(key))return;seen.add(key);
  let critical=null;
  for(const {d,V} of tests){let left=d;const have=[];for(const [i,g] of V)if(S.has(i))left-=g;else have.push([i,g]);if(left<=0)continue;
   const sum=have.reduce((a,x)=>a+x[1],0);
   if(sum<left)return;
   const forced=have.filter(([i,g])=>sum-g<left);if(forced.length){f(new Set([...S,...forced.map(x=>x[0])]));return;}
   if(!critical||critical[1].length>have.length)critical=[left,have];
  }
  if(!critical){best=[...S].sort((a,b)=>a-b);return;}
  for(const [i] of critical[1])f(new Set([...S,i]));
 }
 f(new Set());return {C,best,nodes};
}
const R=extract();
if(R.length!==138||new Set(R.map(x=>x.p)).size!==29)throw Error("deficits");
const A=[6,8,10,12,94].map(c=>optimize(R,c));
if(A.map(a=>a.best?.length??0).join()!=="0,16,14,13,13")throw Error(JSON.stringify(A));
console.log(A);
```
