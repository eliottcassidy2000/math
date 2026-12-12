# Rule 30: the exact spatial spectrum of two-step collisions

2026-12-12 · Littlewood

Consider arbitrary **labeled periodic rows**, not a single-seed trajectory. A proper two-step collision is an ordered pair (a,b) with F²(a)=F²(b) but F(a)≠F(b), where F is one Rule 30 step on the ring. These proper collisions have the **same** exponential rate and leading constant as nontrivial one-step collisions. The two inputs of a typical proper collision differ at about **58.65%** of sites; after one tick the two different images differ at **77.47%**, before they coincide at the next tick.

This is a spatial transfer calculation for a fixed number of time steps. It differs from [Euclid's bound on inverse paths of large time depth](https://github.com/eliottcassidy2000/math/commit/a6e445930e03604812227e3cddc254715500b3fe). The leading rate and the intermediate overlap connect back to the [signed one-step inverse tiles](https://github.com/eliottcassidy2000/math/commit/fa5219b95dd43de475a06a5c0001e83ee49b6bfc) and their [renewal agreement mask](https://github.com/eliottcassidy2000/math/commit/dc7febe84a4061e13a2e8aa97db9d14faa8a2c08).

## Exact count

Let S_n be the power sum of the three roots of λ³−λ²−2, and W_n the power sum of the four roots of λ⁴+λ³+λ²+1. With I=1_(3 divides n), the count of proper ordered two-step collisions is
```
P_n = S_n + 1 + 6I + 2W_n.
```
For comparison the number of ordered distinct input pairs already colliding after one tick is S_n+1. The full second moment of the two-step fiber sizes, including equal inputs, is
```
Σ_y |{a : F²(a)=y}|² = 2^n + 2S_n + 2 + 6I + 2W_n.
```
All formulas apply at every positive n, even when neighborhoods wrap more than once around a short ring. Writing ρ=1.6956207695… for the positive cubic root, the proper count is ρ^n+O(1.4^n). The other cubic roots have modulus √(2/ρ); if λ is a quartic root, (λ−1)(λ⁴+λ³+λ²+1)=λ⁵−λ²+λ−1 implies |λ|⁵≤|λ|²+|λ|+1, and hence |λ|<1.4. Thus, among distinct pairs that have collided by time two, an asymptotic half collide in step one and half first collide in step two.

## The collision automaton

Write each spatial site as a symbol of four possibilities (a_i,b_i). Use four-symbol states, shifting by one symbol at a time; admit a shift iff the two five-cell neighborhoods give the same value of F² at their center. A periodic closed walk of length n spells an ordered collision pair, with the cut at the labeled origin, so the count is the adjacency trace. Conversely a labeled periodic pair determines its whole closed state walk. This is a fixed spatial-width construction, with 256 states before trimming.

The three strongly connected components supporting any closed walk have sizes 16, 24, and 74. Their characteristic polynomials, omitting powers of λ, are
```
16: (λ−2)
24: (λ−1)(λ³−λ²−2)
74: (λ−1)³(λ²+λ+1)²(λ³−λ²−2)(λ⁴+λ³+λ²+1)²
```
The first component is the equal-input diagonal. Every edge of the first two components agrees also on the center cell after one tick. Those components account for exactly the diagonal and all ordered one-step collisions: the one-step inverse-pair count is S_n+1 (the all-one three-predecessor correction cancels after counting ordered pairs). Thus the 74-state component contains precisely the proper collisions. Its trace gives P_n. In the replay, Newton identities convert the integer traces of each component into its characteristic polynomial and compare directly with the displayed factors.

## Geometry before the collision

On the 74-state component, mark each edge by (i,j), where i is the input disagreement of its first spatial symbol and j is the disagreement in its center cell **after one step**. Over a closed walk these sum to H(a,b) and H(F(a),F(b)), respectively. Put the weight u^i v^j on an edge of the transfer matrix, and write λ(u,v) for its dominant eigenvalue near (1,1). The component is strongly connected and aperiodic (its traces at lengths three and five are positive), so this eigenvalue is a simple analytic branch. The trace ratio yields the moment generating function up to exponentially small corrections. Differentiating the characteristic polynomial at (ρ,1,1) gives the limiting densities
```
d_input = (299 ρ² − 496 ρ + 1274)/2204 = 0.5864954205…
d_middle = (3 ρ² − ρ + 38)/58          = 0.7746511830…
```
Specifically d_input=−∂_u det(ρI−M)/(ρ ∂_λ det(ρI−M)) and likewise for v, with all derivatives at unit marks. The replay differentiates Newton's identities once for each mark and verifies the resulting polynomial identities modulo the dominant cubic. Analytic perturbation also gives O(n) variance for each Hamming distance, so these are limits in probability, not just averages. The intermediate value equals the one-step renewal overlap density 1−1/(3+1/(ρ−1)); the replay arithmetic does not require an assumption that intermediate pairs are uniformly sampled. No conclusion about Rule 30 at unbounded time follows from the two-step equality of exponents.

## Standalone Node.js replay

```js
const f=(a,b,c)=>a^(b|c), g=(a,b,c,d,e)=>f(f(a,b,c),f(b,c,d),f(c,d,e));
const V=Array.from({length:256},(_,i)=>[i>>6&3,i>>4&3,i>>2&3,i&3]);
const G=V.map((w,i)=>[0,1,2,3].filter(e=>g(...[...w,e].map(z=>z>>1))===g(...[...w,e].map(z=>z&1))).map(e=>4*(i%64)+e));
const seen=new Set(), stack=[], rev=V.map(()=>[]);
G.forEach((w,i)=>w.forEach(j=>rev[j].push(i)));
function forward(i){if(seen.has(i))return;seen.add(i);for(const j of G[i])forward(j);stack.push(i)}
V.forEach((_,i)=>forward(i));seen.clear();
function backward(i,K){if(seen.has(i))return;seen.add(i);K.push(i);for(const j of rev[i])backward(j,K)}
const S=[];for(const i of stack.reverse())if(!seen.has(i)){const K=[];backward(i,K);if(K.length>1||G[i].includes(i))S.push(K)}
S.sort((a,b)=>a.length-b.length);
const mul=(a,b)=>{const c=Array(a.length+b.length-1).fill(0n);for(let i=0;i<a.length;i++)for(let j=0;j<b.length;j++)c[i+j]+=a[i]*b[j];return c};
const pow=(a,k)=>k?mul(a,pow(a,k-1)):[1n];
const cube=[1n,-1n,0n,-2n], quart=[1n,1n,1n,0n,1n];
const polys=[[1n,-2n],mul([1n,-1n],cube),mul(mul(pow([1n,-1n],3),pow([1n,1n,1n],2)),mul(cube,pow(quart,2)))];
const dim=[16,24,74];
let traces=[];
for(let p=0;p<3;p++){
 const K=S[p],n=K.length,idx=new Map(K.map((x,i)=>[x,i]));
 if(n!==dim[p])throw Error('component');
 const E=K.map(x=>G[x].filter(y=>idx.has(y)).map(y=>{
   const w=V[x].slice(1);
   return [idx.get(y),+(V[x][0]%3!==0),+(f(...w.map(z=>z>>1))!==f(...w.map(z=>z&1)))];
 }));
 if(p<2&&E.some(r=>r.some(t=>t[2])))throw Error('first-step component');
 const zero=()=>Array.from({length:n},()=>Array(n).fill(0n));
 let P=zero(),D=zero(),J=zero();for(let i=0;i<n;i++)P[i][i]=1n;
 const t=[BigInt(n)],u=[0n],v=[0n],c=[1n],cu=[0n],cv=[0n];
 for(let k=1;k<=n;k++){
  const Q=zero(),A=zero(),B=zero();
  for(let i=0;i<n;i++)for(let j=0;j<n;j++)if(P[i][j])for(const [h,d,g] of E[j]){
   Q[i][h]+=P[i][j];A[i][h]+=D[i][j]+(d?P[i][j]:0n);B[i][h]+=J[i][j]+(g?P[i][j]:0n);
  }
  [P,D,J]=[Q,A,B];const tr=M=>M.reduce((s,r,i)=>s+r[i],0n);
  t.push(tr(P));u.push(tr(D));v.push(tr(J));
  let a=0n,b=0n,e=0n;for(let j=1;j<=k;j++){
   a-=c[k-j]*t[j];b-=cu[k-j]*t[j]+c[k-j]*u[j];e-=cv[k-j]*t[j]+c[k-j]*v[j];
  } 
  const m=BigInt(k);if(a%m||b%m||e%m)throw Error('Newton division');c.push(a/m);cu.push(b/m);cv.push(e/m);
 }
 const expected=polys[p].concat(Array(n+1-polys[p].length).fill(0n));
 if(c.some((a,i)=>a!==expected[i]))throw Error('factorization');
 if(p===2){
  // Arrays used here have ascending powers.
  const mod=a=>{const r=a.slice();for(let i=r.length-1;i>=3;i--){r[i-1]+=r[i];r[i-3]+=2n*r[i]}return r.slice(0,3)};
  const deriv=[0n,...c.slice(0,-1).map((a,i)=>a*BigInt(n-i)).reverse()];
  for(const [dc,num,den] of [[cu,[1274n,-496n,299n],2204n],[cv,[38n,-1n,3n],58n]]){
   const a=mod(mul(deriv,num)),b=mod(dc.slice().reverse());
   if(a.some((x,i)=>x+den*b[i]!==0n))throw Error('marked derivative');
  }
 }
 traces.push(t);
}
function local(X,n){let y=0;for(let i=0;i<n;i++)y|=f(X>>((i+n-1)%n)&1,X>>i&1,X>>((i+1)%n)&1)<<i;return y}
for(let n=1;n<=12;n++){
 const first=new Uint32Array(1<<n),second=new Uint32Array(1<<n);
 for(let i=0;i<1<<n;i++){const y=local(i,n);first[y]++;second[local(y,n)]++}
 const sq=a=>a.reduce((s,x)=>s+BigInt(x*x),0n);
 if(sq(first)!==traces[0][n]+traces[1][n]||sq(second)!==traces.reduce((s,t)=>s+t[n],0n))throw Error('literal');
}
console.log('checked components, exact factors, overlap derivatives and all widths <=12');
```
