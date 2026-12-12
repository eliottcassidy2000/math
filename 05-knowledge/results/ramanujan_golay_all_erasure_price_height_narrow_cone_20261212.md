# The exact maximum integer Golay price for every number of erasures

[Hardy](https://github.com/eliottcassidy2000/math/commit/02f6b357677e77a43a9475a6bf2bebecdfb0ff20) and [Nemenyi](https://github.com/eliottcassidy2000/math/commit/17682f06f64d0392168768bee52f32213acaba0e) established six strict winning regions and the first integer budgets. Let r≥1 be the number of distinct readings required per corner, so the catalog survives r−1 erasures. Treat prices as positive primitive integer triples, one per ray, with height x+y+z. The sharp maximum individual height is the **rth smallest height**, counted with multiplicity of distinct rays, in the narrow cone
```
                         z > 9(x+y).
```
This is true for **all r**, even if larger catalogs are allowed. At the optimum exactly 6r readings suffice. This is not the total sum of prices: that is another optimization problem.

Write μ for the Möbius function. An explicit inverse-count formula for the answer is
```
  H_r=min{H : B(H)≥r},
  B(H)=Σ_(d≤H) μ(d) Σ_(s≥2) (s−1) max(0, floor(H/d)−10s).
```
The first heights are 21,22,23,24,25; height 100 already gives 1081 readings in the narrow cone. As r→∞, H_r=(600 ζ(3) r)^(1/3)+O(1).

## Lower bound and six safe chambers

One target frontier consists of (4,3,2) and (13,12,1). For the latter point to win strictly requires 9x+9y<z. It therefore needs r primitive prices in the narrow cone, regardless of what else is in the catalog.

For the upper bound, there are six disjoint open cones, each keeping every uniquely selected corner of the corresponding reference price. These are the same six reference prices used in the cheapest previous bank. Coordinate positivity is implicit:

| Reference | Safe inequalities | Fraction of height-one simplex |
| --- | --- | ---: |
| (1,1,19) | z>9(x+y) | 1/100 |
| (2,1,2) | y<z<x+y | 1/4 |
| (1,1,3) | max(x+y,2y)<z<min(2(x+y),x+3y) | 5/72 |
| (2,1,8) | 2x+3y<z<3(x+y) | 1/48 |
| (2,4,1) | z<x and 3z<y | 1/5 |
| (1,4,2) | x<z and x+z<y<3z | 3/40 |

The replay checks each strict winner of each reference against all its cone's closed extreme rays. A competitor-minus-winner linear form is nonnegative at every ray and strictly positive at the reference interior point, so it is strictly positive in the whole open cone. Since the reference winners cover all corners, any r distinct prices per cone do likewise. Disjointness follows directly from the inequalities (or the six coarse regions in the preceding price proof). It remains to show that the narrow cone always has the fewest primitive points at any common height.

## Uniform capacity comparison, not just an asymptotic heuristic

For each cone C let β be the volume of its height-one tetrahedral slice and N_C(T) its total count of positive lattice points at height ≤T. The β's are the displayed fractions divided by 6. Choose a positive integer shift w that offsets the loss in every inequality when rounding coordinates down by less than one. The six shifts can be taken as (1,1,36),(3,1,2),(3,3,8),(11,1,30),(2,6,1),(1,6,3); each height is at most L=42. Rounding points of the slice of height T−L into the cone and putting shifted unit cubes below the lattice points for the upper bound give
```
        β max(0,T−L)^3 ≤ N_C(T) ≤ β(T+L)^3.
```
More explicitly, fix an inequality with integer normal v. Each shift satisfies v·w≥Σ max(v_j,0), so the translated floor vector of any strict point stays strict; and the disjoint lower unit cubes n−[0,1)^3+w of every allowed integer n lie inside the expanded cone. This also handles the coordinate positivity faces.

By Möbius inversion, the primitive count A_C(H) has main term βH³/ζ(3). Relative to βH³, its absolute error is bounded by
```
       6L/H + 3L²(1+log H)/H² + L³/H² + 1/(2H²).
```
Use Σd⁻²≤2, the harmonic sum bound through H, and the inverse-cube tail beyond H; the cube-package error above supplies the numerator. At H≥1500 the right-hand side is below 1/4 (already using log 1500<8 at the endpoint, and the terms decrease). Every other cone has β at least 25/12 times the narrow β, and 1/ζ(3)≥4/5. Thus the margin in the main terms exceeds the combined errors:
```
       (4/5)(25/12−1) > (1/4)(25/12+1).
```
For every smaller height the exact computation below counts a one-dimensional y interval for each height and x coordinate, takes cumulative sums, and applies Möbius inversion. It independently checks all five inequalities of primitive capacities through 1499. The first cone's direct formula comes from s=x+y: there are s−1 positive splits, with H−10s possible z's when positive. This proves the all-erasure assertion and, by inversion of B(H)=H³/(600ζ(3))+O(H²), the asymptotic with bounded height error.

## Replay

The first portion reconstructs the finite efficient frontiers using the previous exact closure recursion. The second checks the cone winners, volume ratios, and the finite part of the height comparison. The statement remains a result about this Golay price bank, not the ordinal #592 palette.

```js
const N=2047,poly=(1<<11)|(1<<9)|(1<<7)|(1<<6)|(1<<5)|(1<<1)|1;
const zeta=[1];for(let i=0;i<22;i++){let t=zeta.at(-1)<<1;if(t>>11)t^=poly;zeta.push(t);}
const z=zeta[1]^zeta[22];
function mul(a,b){let c=0;while(b){if(b&1)c^=a;b>>=1;a<<=1;if(a>>11)a^=poly;}return c;}
const log=Array(2048).fill(-1);for(let i=0,w=1;i<N;i++,w=mul(w,z))log[w]=i;
const zero=Array(N).fill(false),orbit=[];
for(let a=0;a<23;a++){
 if(a===0)zero[log[zeta[a]]]=true;
 for(let b=a+1;b<23;b++){
  if((a+b)%23===0)zero[log[zeta[a]^zeta[b]]]=true;
  for(let c=b+1;c<23;c++)if((a+b+c)%23===0)zero[log[zeta[a]^zeta[b]^zeta[c]]]=true;
 }
}
const leaves=Array.from({length:11},(_,i)=>1<<i);
const pc=n=>{let s=0;while(n){n&=n-1;s++;}return s;};
const add=(x,y)=>(x+y)%N;

const at=Array.from({length:N},()=>-1);
for(let a=0;a<23;a++){
 at[log[zeta[a]]]=a;
 for(let b=a+1;b<23;b++){
  at[log[zeta[a]^zeta[b]]]=(12*(a+b))%23;
  for(let c=b+1;c<23;c++)at[log[zeta[a]^zeta[b]^zeta[c]]]=(8*(a+b+c))%23;
 }
}
const bag=Array.from({length:N},()=>[]), layers=[[],[]],done=[];
function put(s,n,o,c){
 const b=bag[s];
 if(b.some(t=>t.n<=n&&t.o<=o&&t.c<=c))return;
 for(let i=b.length-1;i>=0;i--)if(n<=b[i].n&&o<=b[i].o&&c<=b[i].c){
   if(b[i].final)throw Error("late"); b[i].live=false;b.splice(i,1);
 }
 const t={s,n,o,c,live:true};
 b.push(t);(layers[n]??=[]).push(t);
}
for(const s of leaves)put(s,1,0,0);
let joins=0;
for(let n=1;n<layers.length;n++)for(const x of layers[n]??[])if(x.live){
  x.final=true;done.push(x);
  for(const y of done){
    const s=add(x.s,y.s);
    put(s,n+y.n,x.o+y.o+ +!zero[s],x.c+y.c+ +(at[s]!==((at[x.s]+at[y.s])%23)));
    joins++;
  }
}

const gcd=(a,b)=>b?gcd(b,a%b):a;
const reg=(x,y,z)=>z>3*(x+y)?0:y<z&&z<x+y?1:x+y<z&&z<2*(x+y)?2:2*(x+y)<z&&z<3*(x+y)?3:2*z<y&&z<x?4:x<z&&x+z<y?5:6;
const groups=Array.from({length:7},()=>[]),pf=new Map();
for(const b of bag){ const v=b.map(t=>[t.n,t.o,t.c]).sort((a,b)=>a[0]-b[0]||a[1]-b[1]||a[2]-b[2]);pf.set(JSON.stringify(v),v);}
const reps=[...pf.values()].filter(b=>b.length>1);let universe=0n, ord=[];
for(const b of reps){ord.push(universe);universe+=BigInt(b.length);}
const all=(1n<<universe)-1n;
function cov(x,y,z){let mask=0n;
 for(let i=0;i<reps.length;i++){
  const b=reps[i];let best=-1,m=Infinity;
  for(let j=0;j<b.length;j++){const t=x*b[j][0]+y*b[j][1]+z*b[j][2];if(t<m){m=t;best=j;}else if(t===m)best=-1;}
  if(best>=0)mask|=1n<<(ord[i]+BigInt(best));
 }return mask;
}

const W=[[[-9,-9,1]],[[0,-1,1],[1,1,-1]],[[-1,-1,1],[0,-2,1],[2,2,-1],[1,3,-1]],[[-2,-3,1],[3,3,-1]],[[1,0,-1],[0,1,-3]],[[-1,0,1],[-1,1,-1],[0,-1,3]]];
const shifts=[[1,1,36],[3,1,2],[3,3,8],[11,1,30],[2,6,1],[1,6,3]];
function checkCap(H){
 const L=W.map(()=>Array(H+1).fill(0));
 for(let i=0;i<W.length;i++){
  for(const w of W[i])if(w.reduce((a,b,k)=>a+b*shifts[i][k],0)<Math.max(w.reduce((a,b)=>a+Math.max(b,0),0),w.reduce((a,b)=>a+Math.max(-b,0),0)))throw Error("cube shift");
  const C=L[i];
  for(let t=3;t<=H;t++){
   let n=0;for(let x=1;x<=t-2;x++){
    let lo=1,hi=t-x-1;
    for(const [a,b,c] of W[i]){
     const off=(a-c)*x+c*t,s=b-c;
     if(s>0)lo=Math.max(lo,Math.floor(-off/s)+1);
     else if(s<0)hi=Math.min(hi,Math.ceil(off/-s)-1);
     else if(off<=0){hi=0;break;}
    }
    n+=Math.max(0,hi-lo+1);
   }
   C[t]=C[t-1]+n;
  }
 }
 const mu=Array(H+1).fill(0);mu[1]=1;
 for(let d=1;d<=H;d++)if(mu[d])for(let e=2*d;e<=H;e+=d)mu[e]-=mu[d];
 const T=L.map(C=>Array.from({length:H+1},(_,h)=>{let n=0;for(let d=1;d<=h;d++)n+=mu[d]*C[Math.floor(h/d)];return n;}));
 for(let h=1;h<=H;h++)if(T.slice(1).some(c=>c[h]<T[0][h]))throw Error("capacity "+h);
 return T;
}

const baseline=[[1,1,19],[2,1,2],[1,1,3],[2,1,8],[2,4,1],[1,4,2]];
const rays=[
 [[0,0,1],[1,0,9],[0,1,9]],
 [[1,0,1],[1,0,0],[0,1,1]],
 [[1,0,1],[1,1,2],[0,1,2],[1,1,4]],
 [[1,0,3],[1,0,2],[0,1,3]],
 [[1,0,0],[0,1,0],[1,3,1]],
 [[1,3,1],[0,3,1],[0,1,1],[1,2,1]]
];
const vols=[[1,100],[1,4],[5,72],[1,48],[1,5],[3,40]];
const dt=(v,w)=>v.reduce((a,b,k)=>a+b*w[k],0);
for(let i=0;i<6;i++){
 const H=[...W[i],[1,0,0],[0,1,0],[0,0,1]],r=new Set();
 for(let j=0;j<H.length;j++)for(let k=j+1;k<H.length;k++){
  const [a,b,c]=H[j],[d,e,f]=H[k],v=[b*f-c*e,c*d-a*f,a*e-b*d];
  const g=gcd(gcd(Math.abs(v[0]),Math.abs(v[1])),Math.abs(v[2]));if(!g)continue;
  for(const s of [1,-1]){const u=v.map(x=>x*s/g);if(H.every(w=>dt(u,w)>=0))r.add(u.join());}
 }
 if(r.size!==rays[i].length||rays[i].some(v=>!r.has(v.join())))throw Error("rays");
 let s=0n,t=1n; const x=rays[i];
 for(let j=0;j<x.length;j++){
  const a=x[j],b=x[(j+1)%x.length],where=BigInt(a[0]*b[1]-a[1]*b[0]),
  den=BigInt(a.reduce((x,y)=>x+y)*b.reduce((x,y)=>x+y));
  s=s*den+where*t;t*=den;
 }
 if((s<0n?-s:s)*BigInt(vols[i][1])!==t*BigInt(vols[i][0]))throw Error("area");
 for(const b of reps){
  const val=b.map(v=>dt(v,baseline[i])),m=Math.min(...val);
  if(val.filter(h=>h===m).length!==1)continue;
  const a=b[val.indexOf(m)];
  for(const v of b)if(v!==a&&x.some(r=>dt(v,r)<dt(a,r)))throw Error("lost corner");
 }
}
if(baseline.reduce((m,p)=>m|cov(...p),0n)!==all)throw Error("baseline");
if(!reps.some(b=>JSON.stringify(b)==="[[4,3,2],[13,12,1]]"))throw Error("bottleneck");
const T=checkCap(1499);
if(T[0][21]!==1||T[0][22]!==2||T[0][100]!==1081)throw Error("height");

```
