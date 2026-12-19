# Twenty-three extra checks at two faults on the span-free 7-wheel

Compare [Shannon's trusted-span full-wheel fault spectrum](https://github.com/eliottcassidy2000/math/blob/20c94a084f03ec17bd4e4f5167c4c306821fddfa/research/shannon-gilbreath-frontier-three-four-errors-and-ceiling.md), [Hadamard's span-free 17-wheel result](https://github.com/eliottcassidy2000/math/blob/0069f28753fce442e21180c07f1b9e64b067e7f0/research/hadamard-gilbreath-spanfree-two-errors-eleven-fixed-six-adaptive.md), and [the span-free 7-wheel one-error budget](https://github.com/eliottcassidy2000/math/blob/12d7caefcd60ecd4ffe6b2be3f6af01c78fd0451/research/hardy-gilbreath-cap-ten-seven-wheel-spanfree-noise-banks.md). Keep the 46-gap cap-ten model and all 43 third-row reads. No trusted span reading is supplied. Each distinct added report is a named physical lower-row cell or prefix position, and the error budget includes baseline and added reports. Recognize the two reference tapes as a class.

**Exact fixed budget at two errors: 23 extra checks on the 7-wheel**, not the 11 enough on the 17-wheel. The bank, zero based with the origin omitted from prefix positions, is:
```
half-gap row:  3 4 12 13 18 19 26 29 30 37 41 42 45
first row:     3 12 18 44
second row:    11 36 39 43
prefix:        17 45
```
Counts of tapes at third-row distances 0,…,4 are 2,7,36,163,592. A rival at distance h requires 5−h added differences against each target because two radius-two error balls intersect iff their centers have distance at most four. Deduplicating and discarding demands implied by stronger subset demands yields 82 masks. Four addresses are forced by saturated demands. To rule out 22 reads, include those and branch on selecting a member of a tightest unmet mask. Disjoint masks give a lower bound on remaining budget. The exact replay checks both bounds.

**Three-error ceiling without span, even on the full wheel.** Change only the last site from 292 to 288. This still passes every prime wheel: check primes through 47, and more than 47 residues cannot be exhausted by 47 sites. The two full physical registers differ exactly once in each of rows 0–3 and at the final prefix. Five mismatches admit a common received register with three errors on either tape; an adaptive reader also cannot distinguish the two along that transcript. Thus absent span the named physical fault ceiling is two, versus four with trusted span. A different error model for reports built from several physical inputs is not covered. These tapes are congruence-admissible, not known consecutive-prime windows.

```js
const O=[0,10,12,16,18,28,30,36,40,42,46,52,60,66,72,78,88,96,100,106,112,120,130,138,148,156,166,168,178,186,196,198,208,210,220,228,238,240,250,252,256,262,270,276,280,282,292].map(v=>v/2);
const diff=a=>a.slice(1).map((v,i)=>Math.abs(v-a[i]));const D=a=>diff(diff(diff(a)));const W=D(diff(O)),T=Array.from({length:1296},(_,i)=>D([i/216|0,(i/36|0)%6,(i/6|0)%6,i%6])[0]);

const leaves=[],g=[];
function walk(n,s,x,b3,b5,b7,hd){
 if(n===46){leaves.push([g.slice(),hd]);return;}
 for(let a=1;a<=5;a++){
  const h=hd+Number(n>=3&&T[x*6+a]!==W[n-3]);if(h>4)continue;
  const t=s+a,u=b3|1<<(t%3),v=b5|1<<(t%5),w=b7|1<<(t%7);
  if(u===7||v===31||w===127)continue;
  g.push(a);walk(n+1,t,(x*6+a)%216,u,v,w,h);g.pop();
 }
}
walk(0,0,0,1,1,1,0);
const check=x=>{if(!x)throw Error("certificate")};

check([0,1,2,3,4].map(h=>leaves.filter(e=>e[1]===h).length).join()==="2,7,36,163,592");
const panel=a=>{let s=0;return [a,diff(a),diff(diff(a)),a.map(x=>s+=2*x)].flat()};
const refs=leaves.filter(x=>!x[1]).map(x=>panel(x[0]));
const B=Array.from({length:181},(_,i)=>1n<<BigInt(i)), map=new Map();
for(const [a,h] of leaves)if(h)for(const t of refs){
 const z=panel(a).reduce((M,v,i)=>v===t[i]?M:M|B[i],0n);
 map.set(z,Math.max(map.get(z)??0,5-h));
}
const pc=x=>{let r=0;for(;x;x&=x-1n)r++;return r;};
const F=[...map].map(([x,r])=>({x,r,p:pc(x)})).sort((a,b)=>a.p-b.p||b.r-a.r),C=[];
for(const a of F)if(!C.some(b=>b.r>=a.r&&(b.x&a.x)===b.x))C.push(a);
let forced=0n;for(const a of C)if(a.r===a.p)forced|=a.x;
const U=C.map(({x,r})=>({x:x&~forced,r:r-pc(x&forced)})).filter(a=>a.r>0);
const bank=[3,4,12,13,18,19,26,29,30,37,41,42,45,49,58,64,90,102,127,130,134,152,180].reduce((v,i)=>v|B[i],0n);
check(C.length===82&&pc(forced)===4&&pc(bank)===23&&C.every(a=>pc(a.x&bank)>=a.r));
const seen=new Set;
function solve(M,left,C){
 if(!C.length)return true;if(left<1||seen.has(M))return false;seen.add(M);
 C=C.slice().sort((a,b)=>pc(a.x)-a.r-(pc(b.x)-b.r)||b.r-a.r);
 let p=0n,n=0;for(const o of C)if(!(p&o.x)){p|=o.x;n+=o.r;if(n>left)return false;}
 for(let q=C[0].x;q;q&=q-1n){
  const s=q&-q,N=[];
  for(const o of C){if(o.x&s){if(o.r>1)N.push({x:o.x^s,r:o.r-1});}else N.push(o);}
  if(solve(M|s,left-1,N))return true;
 }
 return false;
}
check(!solve(forced,22-pc(forced),U));
const alias=O.slice();alias[46]=144;
for(const p of [2,3,5,7,11,13,17,19,23,29,31,37,41,43,47])check(new Set(alias.map(x=>2*x%p)).size<p);
const t=diff(O),a=diff(alias), H=(x,y)=>x.filter((v,i)=>v!==y[i]).length;
check(H(D(t),D(a))===1&&H(panel(t),panel(a))===4);
```
