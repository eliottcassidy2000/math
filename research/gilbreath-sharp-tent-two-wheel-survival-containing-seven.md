# Sharp-tent survival on the two proper wheels containing 7

The [105-wheel threshold](https://github.com/eliottcassidy2000/math/blob/9b021663404007616747380e3915ac5fe364ef9e/research/gilbreath-sharp-tents-coprime-105-scale-threshold.md) rules out the full three-prime wheel for all tent parameters q≥32 when the scale is a unit. Its two projections containing 7 behave differently: each has permanently surviving normalized scale/translation phases.

- **Modulo 21**, exactly 22 phases work for every q≥37, and the same 22 work at each such q. The cutoff is sharp: 24 work at q=36. The paired frontier cycles have period 42, despite the width-independent survival verdict.
- **Modulo 35**, exactly 314 phases work for every q≥8, again as a fixed set. At q=7 just 312 work. The paired frontier cycles have period 35.

Here a phase is (r,m), normalized scale and initial half-gap modulo P after dividing the first label by its unit residue, so the entry label is 1. Distinct phases are not distinct sign words. Some phase cycles take longer to repeat than the survival verdict takes to settle.

## Synchronized frontiers

After the initial two plateau gaps, the forward set starts at relative height z=0 and label 1+4m, provided both intermediate labels are units. For a signed step of magnitude j, choose z'=z±j and set t'=t+2(m+r z'), keeping unit t'. The backward set B_0 contains precisely the states which can pass the final zero-size step. To get B_j, take the preimage of B_(j−1) under the step of magnitude j. Thus a full tent at parameter j exists exactly when the forward set after j and B_j have a common state. The common state retains both z and t and is reached with the same r,m. This is a finite-state instance of the [common-residue constraint in the min-plus solver](https://github.com/eliottcassidy2000/math/blob/650d8290ceb0a305def9b675057b33c44b345613/research/gilbreath-tent-fixed-active-wheel-min-plus.md); separately satisfiable prime projections cannot stand in for a joint signed walk.

Record the ordered pair of frontier sets together with j mod P. An exact repeated state forces every later decision to repeat. An empty set kills all later walks in that phase. The replay checks all 60 and 360 initialized phases respectively. The reported periods are of the frontier pair, not of the eventual yes/no verdict. All statements concern truncated wheels, not prime occurrence.

```js
function solve(P){
const gcd=(a,b)=>b?gcd(b,a%b):a;
const mod=x=>(x%P+P)%P, unit=Array.from({length:P},(_,i)=>gcd(i,P)===1);
const U=unit.flatMap((x,i)=>x?[i]:[]);
const M=Array.from({length:P},(_,i)=>i).filter(m=>unit[mod(1+2*m)]&&unit[mod(1+4*m)]);
const hist=[], open=[];
for(const r of U)for(const m of M){
 const f=new Int16Array(P);for(let x=0;x<P;x++)f[x]=(2*(m+r*x))%P;
 let A=new Set([mod(1+4*m)]), B=new Set();
 for(let x=0;x<P;x++)for(const y of U)if(unit[(y+f[x])%P])B.add(P*x+y);
 const seen=new Map(), ok=[], H=(S)=>[...S].sort((a,b)=>a-b).join();
 for(let q=0;q<=500;q++){
  if(!A.size||!B.size){hist.push({r,m,q,dead:true,ok});break;}
  const phase=q%P,k=phase+'|'+H(A)+';'+H(B);
  if(seen.has(k)){hist.push({r,m,q,start:seen.get(k),ok});break;}
  seen.set(k,q);ok.push([...A].some(x=>B.has(x)));
  const d=(q+1)%P, AA=new Set(), BB=new Set();
  for(const v of A){const x=(v/P)|0,y=v%P;for(const z of [(x+d)%P,(x-d+P)%P]){
    const t=(y+f[z])%P;if(unit[t])AA.add(P*z+t);
  }}
  for(const v of B){const z=(v/P)|0,t=v%P,y=(t-f[z]+P)%P;if(unit[y]){BB.add(P*((z+d)%P)+y);BB.add(P*((z-d+P)%P)+y);}}
  A=AA;B=BB;if(q===500)open.push([r,m]);
 }
}
const core=hist.filter(o=>!o.dead);
const counts=Array.from({length:2*P},(_,i)=>core.filter(o=>{const q=10*P+i;return o.ok[o.start+(q-o.start)%(o.q-o.start)];}).length);
const begins=core.map(x=>[x.r,x.m,x.start,x.q-x.start,x.ok.slice(x.start).filter(Boolean).length]);
const maxStart=Math.max(...core.map(x=>x.start));
const intended=o=>!o.dead;
function ok(o,q){return q<o.ok.length ? o.ok[q] : o.dead ? false : o.ok[o.start+(q-o.start)%(o.q-o.start)];}
let last=-1, pre=0;for(let q=0;q<=Math.max(...hist.map(o=>o.q));q++)if(hist.some(o=>ok(o,q)!==intended(o))){last=q;pre=hist.filter(o=>ok(o,q)).length;}
return {P,n:hist.length,open,count:core.length, periods:[...new Set(core.map(o=>o.q-o.start))],maxStart,last,pre,allCycles:core.every(o=>o.ok.slice(o.start).every(Boolean)),maxDeath:Math.max(...hist.filter(o=>o.dead).map(o=>o.q))};
}
for(const [P,count,onset,period,pre] of [[21,22,37,42,24],[35,314,8,35,312]]){
 const x=solve(P);
 if(x.open.length||!x.allCycles||x.count!==count||x.last+1!==onset||String(x.periods)!==String(period)||x.pre!==pre)throw Error(JSON.stringify(x));
}

```
