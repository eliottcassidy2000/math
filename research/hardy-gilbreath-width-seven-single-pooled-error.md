# Width seven: pool the sign and fresh-bit error budgets

Same width-seven wheel as the [separate-budget study](https://github.com/eliottcassidy2000/math/blob/576d164e3cf0ab40f58ab45812b4e1484600aba9/research/hardy-gilbreath-width-seven-wrong-sign-first-third-bit.md), but now there is **at most one error total** among the 21 signs and all fresh reports; parities remain accurate. A fixed bank may select one third-bit coordinate and any second-bit coordinates. Distinct bit coordinates in the same cell count as distinct reports.

Exactly **nine** fresh reports are needed on the full wheel: one third bit and eight second bits. Either third-bit pin (0,0) or (1,0) works, with the same row-major zero-based second-bit bank `0,7,8,17,19,21,23,24`. Only those two pins can work at all: the 36 equal-second-bit, unlike-hit pairs at sign distance two require the third bit itself to differ. For each unlike-hit pair of equal parity, the combined reported words must have Hamming distance at least three. Restricting to sign distance at most two suffices. After fixing the pin this is an exact bit multicover, with remaining demand 3 minus the sign distance and the pin's contribution.

**No-cell-reread variant:** if the third-bit pin forbids reading the second bit in the same cell, neither pin works even with all other second bits. For the first pin there are actual consecutive-prime witnesses at 4313303 and 3499, half-gap words `4351231` and `6351231`, with first hits 5 and 1. Their sign distance is one. They agree on the first third bit, and their two differing second bits include the first cell. For the second pin, starts 3180757 and 4117259 give `2312435` and `6312435`, first hits none and 1. They differ in two signs and only at that second-bit coordinate; the third bit at that coordinate agrees. Thus the two readings must be at distinct *bit addresses*, not distinct cells.

Replay: use the previous file through the construction of `pairs` (just before `function third`). The recursion below takes any unmet constraint and branches on every remaining eligible bit in it; when exactly as many bits are available as the remaining demand, it forces all of them. The resulting minimum certifies the wheel-level lower bound. It is not a minimum over actual primes alone or for adaptive reading.

```js

function T(w){let r=0,j=0;while(w.length){for(const x of w)r|=(x>>2&1)<<j++;w=w.slice(1).map((x,i)=>Math.abs(x-w[i]))}return r;}
function ds(u,v){let x=u.a.split('/')[1],y=v.a.split('/')[1];return [...x].filter((t,i)=>t!==y[i]).length;}
function pc(n){return n.toString(2).replaceAll("0","").length;}
const C=[...pairs.values()].map(({u,v})=>[u.b^v.b,T(u.w)^T(v.w),3-ds(u,v)]).filter(x=>x[2]>0);
function solve(pin,allowed){
const c=C.map(([b,t,r])=>[b&allowed,r-pc(t&pin)]).filter(x=>x[1]>0);
let best=29,sol=0,seen=new Set();
function walk(m,k){
 if(k>=best||seen.has(m))return;seen.add(m);
 let z=0,slack=Infinity,d=0;
 for(const [b,r] of c){
  const e=r-pc(b&m);if(e<=0)continue;
  const cand=b&~m,f=pc(cand)-e;
  if(f<0||k+e>=best)return;
  if(f<slack){z=cand;slack=f;d=e;if(!f)break;}
 }
 if(!z){best=k;sol=m;return;}
 if(!slack){walk(m|z,k+d);return;}
 while(z){const bit=z&-z;z^=bit;walk(m|bit,k+1);}
}
walk(0,0);return {best,sol};
}
const all=(1<<28)-1;
const out=[solve(1,all),solve(128,all),solve(1,all^1),solve(128,all^128)];
if(C.filter(([b,t,r])=>pc(b)<r).length!==36||C.filter(([b,t,r])=>pc(b)<r).reduce((p,[b,t])=>p&t,all)!==129)throw Error('pin');
if(JSON.stringify(out)!=='[{"best":8,"sol":27918721},{"best":8,"sol":27918721},{"best":29,"sol":0},{"best":29,"sol":0}]')throw Error('optimum');console.log(out);
```
