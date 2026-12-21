# Only three full-shore pin sets can complete this named Gilbreath crown

**Unconditional exclusion of all 81 other three-pin sets.** Fix the nine roots in the [completed independent census](https://github.com/eliottcassidy2000/math/blob/4f52cf997e891d3d6e7ded6097557e40fb7eab72/research/gilbreath-original-nine-crown-all-actual-fixed-phase-complete.md). Of their 84 triples of anchors, an additive positive completion in phase 271 modulo 2310 is possible only if the three pins are the middle column, the last column, or the bottom row. Those three cases have [guarded conditional completions under Dickson](https://github.com/eliottcassidy2000/math/blob/a55525b31ceae481d2c918b7a0b9c01718735315/research/riemann-gilbreath-three-pin-complete-local-and-guarded-shores.md). This result does not claim that any one is attained unconditionally or that changing the specified witnesses leaves the classification unchanged.

## Project the whole local family before scanning the bounded strip

The first census reduced 84 masks to 33 by exact positivity and all-prime local constraints. Each surviving nonstar has a bounded difference between two potential components, including all 25 with an unbounded second direction. For each of these 30 nonstar masks, choose a narrowest bounded pair (first in increasing pair order for ties). Write its difference as t = t_j - t_i, with lower and upper bounds from the exact shortest paths for the difference constraints. Set t_i=0, t_j=t; the last component is still free.

For every prime p below 150, project the allowable **two-dimensional** phase set onto t mod p: keep the residue if some value of the last component protects every required prime site in the entire crown. This is necessary, even if different auxiliary residues are chosen at different primes. A scan that checks only the frozen cells loses this much sharper projection. CRT through 37 and the integer bounds leave **29,880,720** values of t across the 30 charts. Enforcing the rest of the local projections below 150 leaves **9,195**.

The cells with endpoints in the chosen pair now depend solely on t. Each chart still requires 22 or 33 such marked prime sites. Testing them against primes 151 through 997 leaves **6** potential values of t, across masks 140, 161, and 266. Each fails the necessary base-two Fermat congruence at a retained site. Erdős independently replayed these counts and [gave explicit divisors for all six final candidates](https://github.com/eliottcassidy2000/math/blob/a3311b8f3b80a9c7513b1d10193ed435d41001ba/research/erdos-gilbreath-three-pin-explicit-divisor-certificates.md), with no divisor exceeding 1409. Thus all 30 pin sets are excluded without looking at whether any skipped position is composite.

This is the difference between granting an unbounded direction and having room to realize a prime tensor: even with arbitrarily tall roots on the free side, the frozen strip is finite and can be empty. The three full-shore cases are exactly where neither difference needs to be bounded.

## Exact replay

Output rows are [mask,i,j,L,U,CRT classes,values through 37,values after all projections,values after trial divisors,values after Fermat test]. BigInt is used for actual roots and powers; CRT coordinates and all enumerated differences stay in the safe integer range.

```js
const census=(()=>{const X=[127405557782851n,308138266721941n,3116248935301n,48770735955751n,224845326361n,342251757811n,1192487514181n,5091332003248531n,2420506051n];
const T=["3263453436","3263615436","3263633436","3245453436","3245615436","3245633436","3623453436","3623615436","3623633436"];
const W=T.map(w=>{let x=0;return [0,...Array.from(w,d=>x+=2*+d)]});
const mod=(a,p)=>(a%p+p)%p, id=Array.from({length:9},(_,i)=>i);
const primes=Array.from({length:500},(_,i)=>i+13).filter(p=>{for(let d=2;d*d<=p;d++)if(p%d===0)return false;return true});
const killed={}, surviving=[];
for(let mask=0;mask<512;mask++){
 const I=id.filter(i=>mask>>i&1);
 if(I.length!==3)continue;
 const v=Array(6).fill(null),g=Array(6).fill(-1);
 let c=-1;
 for(let j=0;j<6;j++)if(v[j]===null){
  v[j]=j<3?271n:0n;g[j]=++c;
  for(let z=0;z<6;z++)for(const i of I){
   let a=i/3|0,b=3+i%3;
   if(g[a]===c&&v[b]===null){v[b]=X[i]-v[a];g[b]=c;}
   if(g[b]===c&&v[a]===null){v[a]=X[i]-v[b];g[a]=c;}
  }
 }
 const A=id.map(i=>v[i/3|0]+v[3+i%3]), B=id.map(i=>[g[i/3|0],g[3+i%3]]);
 const d=Array.from({length:3},(_,a)=>Array.from({length:3},(_,b)=>a===b?0n:null));
 for(const i of id){const [a,b]=B[i];if(mod(A[i],2310n)!==271n)throw Error();const z=(A[i]-271n)/2310n;if(d[a][b]===null||d[a][b]>z)d[a][b]=z;}
 for(let k=0;k<3;k++)for(let i=0;i<3;i++)for(let j=0;j<3;j++)if(d[i][k]!==null&&d[k][j]!==null){const t=d[i][k]+d[k][j];if(d[i][j]===null||d[i][j]>t)d[i][j]=t;}
 if(d.some((r,i)=>r[i]<0)){killed.negative=(killed.negative??0)+1;continue;}
 const local=[];
 let bad=false;
 for(const p of primes){
  const f=W.map((w,i)=>{const a=Number(mod(A[i],BigInt(p)));const allowed=Array(p).fill(1);for(let t=0;t<p;t++)if(w.some(o=>(a+2310*t+o)%p===0))allowed[t]=0;return allowed;});
  let n=0;
  for(let x=0;x<p;x++)for(let y=0;y<p;y++){const r=[0,x,y];if(id.every(i=>f[i][mod(r[B[i][0]]-r[B[i][1]],p)]))n++;}
  if(!n){killed[p]=(killed[p]??0)+1;bad=true;break;}
  if(p<=37)local.push([p,n]);
  if(p>100)break;
 }
 if(!bad)surviving.push({mask,local,B,A:A.map(String),constants:id.filter(i=>!I.includes(i)&&B[i][0]===B[i][1]).map(i=>[i,A[i].toString()]),d:d.map(r=>r.map(t=>t?.toString()??null))});
}
return {killed,surviving};})();
const result=(()=>{const R=census.surviving;
const T=["3263453436","3263615436","3263633436","3245453436","3245615436","3245633436","3623453436","3623615436","3623633436"];
const W=T.map(w=>{let x=0;return [0,...Array.from(w,d=>x+=2*+d)]});
const P=[];for(let i=13;i<=997;i++){let b=true;for(let j=2;j*j<=i;j++)if(i%j===0){b=false;break;}if(b)P.push(i);}
const mod=(a,p)=>(a%p+p)%p;
function power(a,k,n){let r=1n;for(;k;k>>=1n,a=a*a%n)if(k&1n)r=r*a%n;return r;}
const out=[];
for(const s of R){
 let S=null;
 for(let i=0;i<3;i++)for(let j=i+1;j<3;j++)if(s.d[i][j]!==null&&s.d[j][i]!==null){
  const L=-Number(s.d[j][i]), U=Number(s.d[i][j]);
  if(!S||U-L<S.U-S.L)S={i,j,L,U};
 }
 if(!S)continue;
 const {i,j,L,U}=S,k=3-i-j;
 const forms=s.B.flatMap(([a,b],m)=>a!==b&&[a,b].every(x=>x===i||x===j)?W[m].map(o=>[BigInt(s.A[m])+BigInt(o),a===j?1:-1]):[]);
 const ptest=P.filter(p=>p<150).map(p=>{
 const q=BigInt(p),A=s.A.map(b=>Number((BigInt(b)%q+q)%q)),pass=new Uint8Array(p);
 const allowed=W.map((w,n)=>Array.from({length:p},(_,x)=>w.every(o=>(A[n]+2310*x+o)%p)));
 let g=[0,0,0];
 for(let t=0;t<p;t++){g[j]=t;for(let z=0;z<p;z++){g[k]=z;if(s.B.every(([a,b],h)=>allowed[h][mod(g[a]-g[b],p)])){pass[t]=1;break;}}}
 return [p,pass];
 });
 const basis=ptest.slice(0,7), keep=ptest.slice(7);
 const rest=P.filter(p=>p>=150).map(p=>{
 const q=BigInt(p),f=forms.map(([a,b])=>[Number((a%q+q)%q),mod(b*2310,p)]);
 return[p,f];
 });
 let M=1,A=[0];
 for(const [p,ok] of basis){
  const next=[];
  for(const a of A)for(let k=0;k<p;k++){const x=a+k*M;if(ok[x%p])next.push(x);}
  M*=p; A=next;
 }
 let hits=[],count=0,check=0,after=0;
 for(const r of A)for(let t=r+M*Math.ceil((L-r)/M);t<=U;t+=M){
  count++;
  if(keep.some(([p,pass])=>!pass[mod(t,p)]))continue;
  check++;
  const n=forms.map(([a,b])=>a+2310n*BigInt(b)*BigInt(t));
  if(rest.some(([p,f])=>{const z=mod(t,p);return f.some(([a,b],h)=>(a+b*z)%p===0&&n[h]!==BigInt(p));}))continue;
  after++;
  if(n.every(y=>y>=271n&&power(2n,y-1n,y)===1n))hits.push(t);
 }
 out.push([s.mask,i,j,L,U,A.length,count,check,after,hits]);
}
return out;})();
if(census.surviving.length!==33||result.length!==30||
 result.some(r=>r[9].length)||
 [6,7,8].map(k=>result.reduce((a,r)=>a+r[k],0)).join()!=="29880720,9195,6")throw Error("census");
console.table(result.map(r=>r.slice(0,-1)));
```
