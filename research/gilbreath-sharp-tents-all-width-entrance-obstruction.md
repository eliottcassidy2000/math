# An all-width entrance obstruction for sharp Gilbreath tents

In the sharp tent of torsion parameter q, the half-gap magnitudes form a signed walk of step sizes 0,1,…,q,q,…,1,0. There are 2q+3 half-gaps and 2q+4 labels. Keep the first label u a unit modulo 30; for the local test it suffices to work modulo 15. Let r=s/u mod 15. Here the question is only whether some translation and choice of signs lets **all** labels be units modulo 15; wheels at other primes are not imposed.

For every prime q≥53 the forbidden normalized scale phases are exactly
```
r = 1,2,7,8,13,14  always;
r = 4,11           precisely when q = 1,13,17 mod 30.
```
Every other phase has a local witness. The first pair of permanent bans, r=7,8, already holds at q≥7: no prefix survives the first seven nonzero increments. The next pair r=2,13 dies after 37 increments; the last pair r=1,14 dies after 52. These are literal prefix certificates, not asymptotic estimates. This extends the [marked mod-five slope atlas](https://github.com/eliottcassidy2000/math/blob/e3c20963db1bfbf44bbadbb5e0e790404cd1e98d/research/gilbreath-mod-five-marked-entrance-six-slopes.md); unlike a finite span penalty, a forbidden phase cannot be repaired by any increase in translation.

## One forward and one backward reading

Normalize the entrance to 1. Leave the initial height at zero; subtracting the eventual minimum height merely changes the translation residue m, which is unrestricted. For each m modulo 15, the state is (z,t), height and current label modulo 15, with t a unit. A ±h step reaches z′=z±h and t′=t+2(m+rz′). On the left initialize after *both* zero-height half-gaps, checking both affected labels. On the right require the final zero increment to preserve a unit label.

At level q, apply h=1,…,q forward from the left, and take preimages under h=1,…,q from the right. This is the correct reverse order for the descending half q,…,1. The two finite state sets intersect at the center exactly when a legal full word exists, provided the intersection uses the *same* m. One step updates both sets. Store these two families and q mod 15, so an exact repeated state certifies all future widths. Every family has entered a cycle by q=53 (period divides 30), with the output above. For all integer q≥53 the extra bans at r=4,11 occur for q mod 30 in {1,2,5,9,12,13,16,17,20,24,27,28}; restricting to primes gives the stated three classes.

This excludes actual prime packets whose first prime exceeds 5 in the forbidden phases, without requiring them to be consecutive. Surviving the local test does not give a prime packet or prove Gilbreath's conjecture.

```js
const mod=(x,m)=>(x%m+m)%m;
function atlas(s){
 const good=t=>t%3!==0&&t%5!==0;
 const pos=Array.from({length:225},(_,k)=>k).filter(k=>good(k%15));
 const t2=(t,m,z)=>mod(t+2*(m+s*z),15);
 const mlist=Array.from({length:15},(_,m)=>m).filter(m=>good(t2(1,m,0))&&good(t2(t2(1,m,0),m,0)));
 let F=mlist.map(m=>new Set([t2(t2(1,m,0),m,0)]));
 let B=mlist.map(m=>new Set(pos.filter(k=>good(t2(k%15,m,Math.floor(k/15))))));
 const seen=new Map(),sig=(q)=>[q%15,...F,...B].map(x=>typeof x==="number"?x:[...x].sort((a,b)=>a-b).join(",")).join("|");
 const alive=[],fsize=[];
 for(let q=0;;q++){
  const key=sig(q);if(seen.has(key))return{start:seen.get(key),period:q-seen.get(key),alive,fsize};
  seen.set(key,q);alive.push(F.some((set,j)=>[...set].some(k=>B[j].has(k))));fsize.push(F.reduce((acc,x)=>acc+x.size,0));
  const h=(q+1)%15;
  F=F.map((set,j)=>{const m=mlist[j],out=new Set();for(const k of set)for(const d of [-h,h]){const z=mod(Math.floor(k/15)+d,15),t=t2(k%15,m,z);if(good(t))out.add(15*z+t);}return out;});
  B=B.map((set,j)=>{const m=mlist[j],out=new Set();for(const k of set)for(const d of [-h,h]){const z=Math.floor(k/15), t=mod(k%15-2*(m+s*z),15);if(good(t))out.add(15*mod(z+d,15)+t);}return out;});
 }
}

const always=[1,2,7,8,13,14], periodic=[4,11], banned=[1,2,5,9,12,13,16,17,20,24,27,28];
for(let s=0;s<15;s++){
 const a=atlas(s);
 if(a.start>53||30%a.period)throw Error("bad cycle");
 for(let q=53;q<83;q++){
  const alive=a.alive[a.start+(q-a.start)%a.period];
  if(alive=== (always.includes(s)||periodic.includes(s)&&banned.includes(q%30)))throw Error("bad phase");
 }
}
for(const [s,q] of [[7,7],[8,7],[2,37],[13,37],[1,52],[14,52]])
 if(atlas(s).fsize.indexOf(0)!==q)throw Error("bad prefix");
console.log("all fifteen certificates pass");
```
