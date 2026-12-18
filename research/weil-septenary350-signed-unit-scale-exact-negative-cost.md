# Signed scale one costs exactly 115 negative rows on both 350-row Fano carriers

The [asymmetric positivity theorem](https://github.com/eliottcassidy2000/math/blob/0de14bbc1e4f4cab4a1d0f01c9632bf07e355635/research/septenary350-asymmetric-positive-scales-and-distinct-exclusion.md) says the two named 350-permutation carriers first admit a nonnegative lift at scale seven. Their [signed scale-one existence](https://github.com/eliottcassidy2000/math/blob/e9ceec3e76455d11c23a6b42d7cacaf08b1277a6/research/septenary39-target-specific-cofinite-carriers-350.md) leaves a quantitative question. On **either** carrier, allowing arbitrary asymmetric integer coefficients:

- The least negative mass at scale one is **115**, so the least total absolute coefficient mass is 269.
- The least possible maximum absolute coefficient at scale one is **3**.
- A bank with every coefficient in {−1,0,1} is impossible at **every** positive scale on either carrier. This extends the nonnegative distinct-row exclusion to signed distinct banks.

A single order-21-invariant lift attains both scale-one optima on each carrier. Eight aggregate profiles reach the mass bound; this does not assert that all eight split into actual banks. The unrestricted 39-row problem is not decided.

## Projection that preserves signed lower bounds

For orbit O of the order-21 subgroup, let X_O be the **sum** of signed row coefficients in O. Its normalized coefficient is X_O/|O|, not necessarily integral. The operator taking these rational averages commutes with transport, so the 26-column orbit-sum matrix sends X_O/|O| to D at scale one, or to dD at scale d. Since X_O is integral, this replaces the asymmetric 350-variable problem by 26 orbit totals subject to necessary equations. The [indicator case](https://github.com/eliottcassidy2000/math/blob/0de14bbc1e4f4cab4a1d0f01c9632bf07e355635/research/septenary350-asymmetric-positive-scales-and-distinct-exclusion.md) uses nonnegative totals; here
```
Σ_O (−X_O)_+ ≤ Σ_rows (−z_row)_+,
|X_O| ≤ c |O| whenever |z_row| ≤ c.
```
The first inequality is tight only if each orbit is free from cancellation of opposite signs. Both inequalities hold before imposing any invariance on the underlying bank.

The rational orbit system has rank 23, so three free orbit **totals** determine the rest. Enumerate each free total between −B and 39d+B when testing negative budget B. For amplitude c also intersect this interval with [−c|O|,c|O|], and take B=floor((350c−39d)/2), forced by total absolute mass at most 350c. Rank reduction plus bounded free coordinates is exhaustive. At d=1, B=115 yields minimum 115 and eight projected minimizers, while c=2 gives none even with B=330. For c=1 only 1≤d≤8 can fit, and no projected solution survives. The same explicit certificate on each bank has negative mass 115 and maximum 3, with transport verified in all 1,225 cells.

This uses the [three-coordinate positivity cone](https://github.com/eliottcassidy2000/math/blob/3c4e69d4b7284fae29dfb506de73359bc813812f/research/septenary350-two-carriers-exact-conductor-and-hilbert-basis.md) as a removal of unknowns, not as a positivity assumption. The [scale-four signed repairs](https://github.com/eliottcassidy2000/math/blob/763c5c1cdbb350a42636fcc6b2ac6330b81ba578/research/heraclitus-septenary39-simple-signed-cost-at-four-and-twenty-four.md) distinguish amplitude from negative mass; the [atlas norm-divisibility test](https://github.com/eliottcassidy2000/abstract-structures/blob/19ba685b77487e4d856a84194784b2235abc736e/abstract-concepts/septenary39-orbit-norm-divisibility-asymmetric-scale-obstruction.md) explains why integral totals must survive the averaging. The signed repair bounds here are attained, not merely lower bounds for a projected relaxation.

## Replay

Use the [minimum-lift compiler](https://github.com/eliottcassidy2000/math/blob/ca343eb82eeaab48f143e43f200b8b5e88fbf623/research/littlewood-septenary39-outside-all-minimum-invariant-lifts.md) for the definitions through `cact`: leave its setup of `V,perms,desired,cells,bas,GA,act,cact` unchanged. Omit its trailing checks, and append the following. The three free coordinates are in total-multiplicity units on the asymmetric branch, and per-row units on the optional symmetric branch. Rational row reduction is exact. The subsequent finite test uses only small exact integers.

```js
function subgroup(gs){
 let G=[V],s=new Set([V.join()]);for(const p of G)for(const g of gs){
   let q=p.map(x=>g[x-1]);if(!s.has(q.join())){G.push(q);s.add(q.join());}
 }return GA.filter((a,i)=>s.has(bas[i].join()));
}
const B=(u,v,w)=>V.map(x=>(x&1?u:0)^(x&2?v:0)^(x&4?w:0));
const singer=B(2,4,3);const G21=subgroup([singer,...bas.filter(b=>subgroup([singer,b]).length===21).slice(0,1)]);
const G7=subgroup([singer]); 
function orbitMatrix(G, pool){
 const seen=new Set(), O=[], X=[];
 for(const p of pool.keys())if(!seen.has(p)){
   const pp=[...new Set(G.map(g=>act([...p].map(Number),g).join("")))];
   if(pp.some(q=>!pool.has(q)))throw Error("not invariant");
   pp.forEach(x=>seen.add(x));O.push(pp);
   const c=new Int32Array(1225);for(const q of pp)for(const i of cells([...q].map(Number)))c[i]++;
   X.push(c);
 }
 const seen2=new Set(), J=[];
 for(let i=0;i<1225;i++)if(!seen2.has(i)){J.push(i);for(const g of G)seen2.add(cact(i,g));}
 return {O,X,J,Y:X.map(x=>J.map(j=>x[j])),tar:J.map(j=>desired[j]),pos:O.map(z=>pool.get(z[0]))};
}

const common=["2143576","1235476","1254637","1543276","1237654","1257634","1256437","1367452"];
const carriers=["1347562","1347256"].map(k=>new Map([...common,k].flatMap(x=>GA.map(g=>[act([...x].map(Number),g).join(""),1]))));

const gcd=(a,b)=>b?gcd(b,a%b):a<0n?-a:a;
function frac(n,d=1n){if(!n)return [0n,1n];let g=gcd(n,d)*(d<0n?-1n:1n);return [n/g,d/g];}
const plus=(a,b)=>frac(a[0]*b[1]+a[1]*b[0],a[1]*b[1]);
const minus=(a,b)=>frac(a[0]*b[1]-a[1]*b[0],a[1]*b[1]);
const times=(a,b)=>frac(a[0]*b[0],a[1]*b[1]);
const div=(a,b)=>frac(a[0]*b[1],a[1]*b[0]);
function rref(Y,b){
 const W=b.map((x,i)=>Y.map(y=>frac(BigInt(y[i]))).concat([frac(BigInt(x))]));
 const n=Y.length,m=b.length, P=[];
 for(let j=0,row=0;j<n;j++){
  const i=W.findIndex((r,i)=>i>=row&&r[j][0]);if(i<0)continue;
  [W[i],W[row]]=[W[row],W[i]];let t=W[row][j];W[row]=W[row].map(x=>div(x,t));
  for(let i=0;i<m;i++)if(i!==row&&W[i][j][0]){let t=W[i][j];W[i]=W[i].map((x,k)=>minus(x,times(t,W[row][k])));}
  P.push(j);row++;
 }
 const F=Array.from({length:n},(_,i)=>i).filter(i=>!P.includes(i));
 let T=Array.from({length:n},(_,j)=>{
  if(F.includes(j))return [frac(0n),...F.map(i=>frac(BigInt(i===j)))];
  let r=W[P.indexOf(j)];
  return [r[n],...F.map(i=>[-r[i][0],r[i][1]])];
 });
 return {F,T};
}
function minNeg(E,d,cap,agg,distinct){
 const sizes=E.O.map(o=>o.length),p=rref(E.Y,E.tar),F=p.F;
 const denom=F.map(i=>agg?sizes[i]:1), bound=F.map(i=>agg?1:sizes[i]);const lows=F.map((i,j)=>Math.ceil(-Math.min(cap,distinct?distinct*sizes[i]:cap)/bound[j]));const highs=F.map((i,j)=>Math.floor(Math.min(39*d+cap,distinct?distinct*sizes[i]:39*d+cap)/bound[j]));
 if(F.length!==3)throw Error("free");
 const B=p.T.map((x,i)=>{
   let v=x.map(([a,b],j)=>frac(a*BigInt(sizes[i]),b*BigInt(j?denom[j-1]:1)));
   let l=v.reduce((t,[a,b])=>t*b/gcd(t,b),1n);
   return {l:Number(l),K:v.map(([a,b])=>Number(a*l/b)),div:agg?1:sizes[i]};
 });
 let best=cap+1,ans=[],tried=0;
 for(let u=lows[0];u<=highs[0];u++)
 for(let v=lows[1];v<=highs[1];v++)
 for(let w=lows[2];w<=highs[2];w++){
   const f=[d,u,v,w];let t=0, X=[];
   for(const {l,K,div} of B){
    const x=K[0]*d+K[1]*u+K[2]*v+K[3]*w;
    if(x%(l*div)){t=cap+1;break;}
    const y=x/l;if(distinct&&Math.abs(y)>distinct*sizes[X.length]){t=cap+1;break;}X.push(y);if(y<0)t-=y;if(t>best)break;
   }
   tried++;
   if(X.length!==sizes.length||t>best||t>cap)continue;
   if(t<best){best=t;ans=[];}ans.push([f,X]);
 }
 return {best,ans,F,sizes,tried,B,reps:E.O.map(x=>x[0])};
}

const z=[0,0,0,0,-1,-1,1,1,2,2,1,1,-1,0,2,0,1,1,-3,-3,-1,-1,0,0,0,0];
for(const C of carriers){
 const E=orbitMatrix(G21,C);
 if(C.size!==350||G21.length!==21||E.O.length!==26)throw Error("carrier");
 const out=new Int32Array(1225);let neg=0,cap=0;
 E.O.forEach((O,i)=>{
  neg+=Math.max(0,-z[i])*O.length;cap=Math.max(cap,Math.abs(z[i]));
  for(const p of O)for(const cell of cells([...p].map(Number)))out[cell]+=z[i];
 });
 if(out.some((x,i)=>x!==desired[i])||neg!==115||cap!==3)throw Error("certificate");
 const N=minNeg(E,1,115,true);
 if(N.best!==115||N.ans.length!==8)throw Error("negative budget");
 if(minNeg(E,1,330,true,2).ans.length)throw Error("amplitude 2");
 for(let d=1;d<=8;d++)
  if(minNeg(E,d,Math.floor((350-39*d)/2),true,1).ans.length)throw Error("signed distinct");
}
```
