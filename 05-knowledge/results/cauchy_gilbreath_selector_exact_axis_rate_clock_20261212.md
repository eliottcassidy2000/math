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
