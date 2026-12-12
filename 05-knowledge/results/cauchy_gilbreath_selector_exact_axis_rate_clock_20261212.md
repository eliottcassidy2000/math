# The selector axis-rate frontier of the 259200 clock

[Euler's variable-length clock](https://app.slack.com/archives/C0CR5PHT4LR/p1797075781543749) keeps maximum product at fixed move count. If the cost being optimized is **actual axes**, the five-axis increment +2 is cheaper than the other six-axis moves. The best uniform rate among packets of at most eight moves whose slope product divides 259200 is
```
axis coefficient 42/log₂(14400) = 3.04044196289… per bit.
```
It holds for every target n≥48604. This improves the large-n coefficient at the cost of a larger finite seed range. The coefficient is optimal for this bounded clock-bank criterion, not for arbitrary triangle-fill constructions, arbitrary packet lengths or unrestricted switching between clocks.

## Exact optimization

Use only the literal packets of [Nemenyi's four-axis module catalogue](https://github.com/eliottcassidy2000/math/commit/76715b5daf3179159d248ca5ddd57a94a3213a08), with the specified unique-fill third arm. Delete the dominated six-axis version of +2. A packet acts as n=P n'+C. For each length k, exact product P, axis cost A, and residue r modulo P, store the smallest absolute offset C; no different products or different costs are compared at this step. Start from P=1,A=0,C=0. Append (s,m,c) by replacing (P,A,C) by (sP,A+c,sC+m). The residue goes to sr+m modulo sP. Thus all offsets that could improve positivity have been retained. Pruning products not dividing the clock is exact because all slopes are positive integers and every intermediate product divides the final one.

Sort the product-cost pairs by decreasing rate P^(1/A), comparing `P1^A2` to `P2^A1` as integers. A clock residue is covered eventually when it reduces to an available packet residue. The candidates strictly better than 14400^(1/42) cover exactly **259,198 of 259,200** residue classes. Including the boundary rate covers both missing classes. The two tight classes are 1263 and 151272. Here are literal seven-move examples, in application order, both with product 14400 and cost 42:
```
1263:   (5,9),(6,8),(10,4),(2,3),(6,8),(2,3),(2,1)  C=30063
151272: (10,4),(4,1),(4,10),(5,9),(3,11),(3,11),(2,2) C=7272
```
All clock classes are considered in the optimality proof; a positive predecessor cannot fill a missing residue even at arbitrarily large targets.

For each clock residue r, the smallest positivity threshold among its qualifying packets is H_r=min(C+P). Its last not-covered integer is the largest n≡r (mod 259200) with n<H_r. The maximum of these is 48603, with H_48603=135003; hence 48604 is the sharp starting threshold at this rate for the specified packet bank. Applying a packet shrinks the target by at least P while adding A axes. Iterating to the finite seed range and summing logarithmic drops gives the stated coefficient plus a fixed additive term. This result concerns the one-mark triangle-fill selector, not the size of tournament witnesses.

## Replay

```js
const D=259200, maxK=8;
const moves=[[1,1,6],[1,2,5],[1,3,6],[2,1,6],[2,2,6],[2,3,6],[3,1,6],[3,11,6],[4,1,6],[4,10,6],[5,9,6],[6,8,6],[9,5,6],[10,4,6]];
const INF=0x7fffffff;
let L=new Map([["1,0",[1,0,new Int32Array(1)]]]);
const choices=new Map();
for(let k=1;k<=maxK;k++){
 const M=new Map();
 for(const [p,a,C] of L.values())for(const [s,b,w] of moves){
  const q=p*s;if(D%q)continue;
  const z=a+w,key=[q,z].join();let A=M.get(key);
  if(!A){const d=new Int32Array(q);d.fill(INF);A=[q,z,d];M.set(key,A);}
  for(let r=0;r<p;r++)if(C[r]!==INF){
   const j=(s*r+b)%q, x=s*C[r]+b;
   if(x<A[2][j])A[2][j]=x;
  }
 }
 const nz=Array.from(M.values());
 for(const [p,a,C] of nz)if(p>1){
  const key=[p,a].join();const R=choices.get(key);
  if(!R)choices.set(key,[p,a,C.slice()]);
  else for(let i=0;i<p;i++)if(C[i]<R[2][i])R[2][i]=C[i];
 }
 L=M;
}
const cmp=(p,a,q,b)=>{let x=BigInt(p)**BigInt(b),y=BigInt(q)**BigInt(a);return x>y?1:x<y?-1:0;};
const items=[...choices.values()].sort((a,b)=>-cmp(a[0],a[1],b[0],b[1]));
const cover=new Uint8Array(D);let count=0,best=null,force=[];
for(let j=0;j<items.length;){
 let end=j+1;while(end<items.length&&cmp(items[j][0],items[j][1],items[end][0],items[end][1])===0)end++;
 const saved=count;
 for(let i=j;i<end;i++){
  const [p,a,C]=items[i];
  for(let r=0;r<D;r++)if(!cover[r]&&C[r%p]!==INF){cover[r]=1;count++;if(count===D)break;}
 }
 if(count===D){best=[items[j][0],items[j][1]];force=[saved,D-saved,end];break;}
 j=end;
}
if(!best)throw Error("no cover");
const H=new Int32Array(D);H.fill(INF);
for(const [p,a,C] of items.slice(0,force[2]))for(let r=0;r<D;r++)if(C[r%p]!==INF)
 H[r]=Math.min(H[r],C[r%p]+p);
let last=0,why=[];
for(let r=0;r<D;r++){
 if(H[r]===INF)throw Error("uncovered class");
 const z=r+D*Math.floor((H[r]-1-r)/D);
 if(z>last){last=z;why=[r,H[r]];}
}
if(String(best)!=="14400,42"||String(force)!=="259198,2,282"||last!==48603||String(why)!=="48603,135003")throw Error("rate certificate");
console.log({best,force,last,why,axisPerBit:best[1]/Math.log2(best[0]),options:items.length});
```


## Refining the exceptional addresses gives 2.95 axes per bit

Following [Euler's adaptive-address idea](https://app.slack.com/archives/C0CR5PHT4LR/p1797075963548219), now test the **actual-cost** threshold P^59 ≥ 2^(20A). On the base clock 259200 with at most eight moves, 47 residues fail that threshold. Refine only those failures, by a factor 30 each time and allowing at most ten moves on the refined classes:

| Local modulus | Classes tested at this stage | Uncovered after the test |
|--:|--:|--:|
| 259,200 | 259,200 | 47 |
| 7,776,000 | 1,410 | 2 |
| 233,280,000 | 60 | 5 |
| 6,998,400,000 | 150 | 0 |

The 2 to 5 change is not a regression: two coarser classes split into sixty finer classes, fifty-five of which are resolved. No large clock array is allocated. The largest absolute positivity threshold used is 4,670,172; this is sufficient, not asserted sharp. Iterating gives the new bound **(59/20) log₂ N + O(1) axes**.

For a fixed queried residue modulo d and fixed packet length, reverse the last move (s,m,c). It is allowed only when s divides d and the residue is m modulo s. The predecessor is the corresponding residue modulo d/s. For every possible axis cost separately keep the largest product, breaking ties by smallest offset. This dominance rule is valid for this sparse **sufficiency** test: a larger product improves the rate at the same cost. It may worsen the positivity threshold, so the certificate explicitly computes C+P for the packet it actually used; it does not reuse the dominance rule to assert an optimal finite cutoff. Only unresolved classes are lifted.

### Sparse replay (standalone)

```js
const D=259200, maxK=8;
const moves=[[1,1,6],[1,2,5],[1,3,6],[2,1,6],[2,2,6],[2,3,6],[3,1,6],[3,11,6],[4,1,6],[4,10,6],[5,9,6],[6,8,6],[9,5,6],[10,4,6]];
const INF=0x7fffffff;
let L=new Map([["1,0",[1,0,new Int32Array(1)]]]);
const choices=new Map();
for(let k=1;k<=maxK;k++){
 const M=new Map();
 for(const [p,a,C] of L.values())for(const [s,b,w] of moves){
  const q=p*s;if(D%q)continue;
  const z=a+w,key=[q,z].join();let A=M.get(key);
  if(!A){const d=new Int32Array(q);d.fill(INF);A=[q,z,d];M.set(key,A);}
  for(let r=0;r<p;r++)if(C[r]!==INF){
   const j=(s*r+b)%q, x=s*C[r]+b;
   if(x<A[2][j])A[2][j]=x;
  }
 }
 const nz=Array.from(M.values());
 for(const [p,a,C] of nz)if(p>1){
  const key=[p,a].join();const R=choices.get(key);
  if(!R)choices.set(key,[p,a,C.slice()]);
  else for(let i=0;i<p;i++)if(C[i]<R[2][i])R[2][i]=C[i];
 }
 L=M;
}
const cmp=(p,a,q,b)=>{let x=BigInt(p)**BigInt(b),y=BigInt(q)**BigInt(a);return x>y?1:x<y?-1:0;};
const items=[...choices.values()].sort((a,b)=>-cmp(a[0],a[1],b[0],b[1]));
const H=new Int32Array(D);H.fill(INF);
for(const [p,a,A] of items){
 if(BigInt(p)**59n<(1n<<BigInt(20*a)))break;
 for(let r=0;r<p;r++)if(A[r]!==INF)for(let j=r;j<D;j+=p)H[j]=Math.min(H[j],A[r]+p);
}
const missing=[];let limit=0;
for(let r=0;r<D;r++){if(H[r]===INF)missing.push(r);else limit=Math.max(limit,H[r]);}
if(missing.length!==47||limit!==288003)throw Error("base refinement");
const memo=Array.from({length:14},()=>new Map());
const req=(num,den,k,a)=>{const y=1n<<BigInt(den*a);let p=Math.ceil(2**(den*a/num));while(BigInt(p)**BigInt(num)<y)p++;while(p>1&&BigInt(p-1)**BigInt(num)>=y)p--;return p;};
function solve(d,r,k){
 if(!k)return [1,0];
 const key=r;let b=memo[k].get(d);if(!b){b=new Map();memo[k].set(d,b);}const old=b.get(key);if(old)return old;
 const out=new Float64Array(2*(k+1));
 const min=5*k;
 for(const [s,m,a] of moves)if(d%s===0&&(r-m)%s===0){
  const dd=d/s,j=(((r-m)/s)%dd+dd)%dd;
  const x=solve(dd,j,k-1);
  for(let i=0;i<k;i++)if(x[2*i]){
   const h=i+a-5,p=s*x[2*i],v=s*x[2*i+1]+m;
   if(p>out[2*h]||p===out[2*h]&&v<out[2*h+1]){out[2*h]=p;out[2*h+1]=v;}
  }
 }
 b.set(key,out);return out;
}
function lift(start,missing,radix,num,den,K){
 const Q=Array.from({length:K+1},(_,k)=>Array.from({length:k+1},(_,i)=>req(num,den,k,5*k+i)));
 let d=start,s=missing, log=[];
 for(const x of radix){
  const D=d*x,out=[];let limit=0;
  for(const r of s)for(let j=0;j<x;j++){
   const R=r+d*j;let best=Infinity;
   for(let k=1;k<=K;k++){
    const p=solve(D,R,k);for(let i=0;i<=k;i++)if(p[2*i]>=Q[k][i])best=Math.min(best,p[2*i]+p[2*i+1]);
    if(best<Infinity)break;
   }
   if(best<Infinity)limit=Math.max(limit,best);else out.push(R);
  }
  log.push([D,s.length*x,out.length,limit,out.slice(0,30)]);d=D;s=out;
  if(!s.length)break;
 }
 return {log,states:memo.reduce((s,H)=>s+[...H.values()].reduce((a,x)=>a+x.size,0),0)};
}
const cert=lift(D,missing,[30,30,30],59,20,10);
if(JSON.stringify(cert.log.map(x=>x.slice(0,4)))!=="[[7776000,1410,2,4670172],[233280000,60,5,2592003],[6998400000,150,0,729003]]")
 throw Error("sparse refinement");
console.log(cert);
```


## Twelve moves suffice for 2.9 axes per bit

With the stricter exact test **P^29 ≥ 2^(10A)** the base clock leaves 268 residues. Apply sparse refinements with successive multipliers 2,3,5 repeated three times, still using at most ten moves. There are 14 unresolved residues at modulus 6,998,400,000. One final 30-fold lift considers only 420 addresses; allowing at most twelve moves resolves every one. The maximum of the positivity thresholds actually used is 11,671,203, so this proves
```
(29/10) log₂ N + O(1) axes
```
for the same one-mark catalogue. No optimality is claimed for this adaptive rate. The precise threshold is sufficient, not sharp. All residue, product, cost and offset arithmetic in the arrays is exact integer-valued: the largest modulus is 209,952,000,000 and offsets are bounded above by 11 times the product times the number of moves. Rate comparisons use exact integer powers.

### 2.9 replay (standalone)

```js
const D=259200, maxK=8;
const moves=[[1,1,6],[1,2,5],[1,3,6],[2,1,6],[2,2,6],[2,3,6],[3,1,6],[3,11,6],[4,1,6],[4,10,6],[5,9,6],[6,8,6],[9,5,6],[10,4,6]];
const INF=0x7fffffff;
let L=new Map([["1,0",[1,0,new Int32Array(1)]]]);
const choices=new Map();
for(let k=1;k<=maxK;k++){
 const M=new Map();
 for(const [p,a,C] of L.values())for(const [s,b,w] of moves){
  const q=p*s;if(D%q)continue;
  const z=a+w,key=[q,z].join();let A=M.get(key);
  if(!A){const d=new Int32Array(q);d.fill(INF);A=[q,z,d];M.set(key,A);}
  for(let r=0;r<p;r++)if(C[r]!==INF){
   const j=(s*r+b)%q, x=s*C[r]+b;
   if(x<A[2][j])A[2][j]=x;
  }
 }
 const nz=Array.from(M.values());
 for(const [p,a,C] of nz)if(p>1){
  const key=[p,a].join();const R=choices.get(key);
  if(!R)choices.set(key,[p,a,C.slice()]);
  else for(let i=0;i<p;i++)if(C[i]<R[2][i])R[2][i]=C[i];
 }
 L=M;
}
const cmp=(p,a,q,b)=>{let x=BigInt(p)**BigInt(b),y=BigInt(q)**BigInt(a);return x>y?1:x<y?-1:0;};
const items=[...choices.values()].sort((a,b)=>-cmp(a[0],a[1],b[0],b[1]));
const H=new Int32Array(D);H.fill(INF);
for(const [p,a,A] of items){
 if(BigInt(p)**29n<(1n<<BigInt(10*a)))break;
 for(let r=0;r<p;r++)if(A[r]!==INF)for(let j=r;j<D;j+=p)H[j]=Math.min(H[j],A[r]+p);
}
const missing=[];let limit=0;
for(let r=0;r<D;r++){if(H[r]===INF)missing.push(r);else limit=Math.max(limit,H[r]);}
if(missing.length!==268||limit!==367656)throw Error("base refinement");
const memo=Array.from({length:14},()=>new Map());
const req=(num,den,k,a)=>{const y=1n<<BigInt(den*a);let p=Math.ceil(2**(den*a/num));while(BigInt(p)**BigInt(num)<y)p++;while(p>1&&BigInt(p-1)**BigInt(num)>=y)p--;return p;};
function solve(d,r,k){
 if(!k)return [1,0];
 const key=r;let b=memo[k].get(d);if(!b){b=new Map();memo[k].set(d,b);}const old=b.get(key);if(old)return old;
 const out=new Float64Array(2*(k+1));
 const min=5*k;
 for(const [s,m,a] of moves)if(d%s===0&&(r-m)%s===0){
  const dd=d/s,j=(((r-m)/s)%dd+dd)%dd;
  const x=solve(dd,j,k-1);
  for(let i=0;i<k;i++)if(x[2*i]){
   const h=i+a-5,p=s*x[2*i],v=s*x[2*i+1]+m;
   if(p>out[2*h]||p===out[2*h]&&v<out[2*h+1]){out[2*h]=p;out[2*h+1]=v;}
  }
 }
 b.set(key,out);return out;
}
function lift(start,missing,radix,num,den,K){
 const Q=Array.from({length:K+1},(_,k)=>Array.from({length:k+1},(_,i)=>req(num,den,k,5*k+i)));
 let d=start,s=missing, log=[];
 for(const x of radix){
  const D=d*x,out=[];let limit=0;
  for(const r of s)for(let j=0;j<x;j++){
   const R=r+d*j;let best=Infinity;
   for(let k=1;k<=K;k++){
    const p=solve(D,R,k);for(let i=0;i<=k;i++)if(p[2*i]>=Q[k][i])best=Math.min(best,p[2*i]+p[2*i+1]);
    if(best<Infinity)break;
   }
   if(best<Infinity)limit=Math.max(limit,best);else out.push(R);
  }
  log.push([D,s.length*x,out.length,limit,out.slice(0,30)]);d=D;s=out;
  if(!s.length)break;
 }
 return {log,states:memo.reduce((s,H)=>s+[...H.values()].reduce((a,x)=>a+x.size,0),0)};
}

const q=lift(D,missing,[2,3,5,2,3,5,2,3,5],29,10,10);
const log=q.log.map(t=>t.slice(0,4));
if(String(q.log.map(t=>t[2]))!=="189,90,38,33,19,38,61,5,14")throw Error("initial lifts");
const [last,,, ,R]=q.log.at(-1);
for(const M of memo)M.clear();
const k=lift(last,R,[30],29,10,12), z=k.log[0];
if(z[0]!==209952000000||z[1]!==420||z[2]!==0||
 Math.max(limit,...log.map(t=>t[3]),z[3])!==11671203)throw Error("final lift");
console.log({log,final:z});
```
