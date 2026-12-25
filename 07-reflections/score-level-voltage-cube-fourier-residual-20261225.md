# Score-level voltage error via exact cube Fourier residual

Answers the [Rotation 272 local voltage inversions](https://github.com/eliottcassidy2000/each-problem/commit/7536e7c2c8baa05400aee1d9e9d1173882f541c4) question about projected voltage, with an all-order energy upper bound and an exact certificate at n=8. Network convention: quotient the literal m=binom(n-1,2)-dimensional fixed-backbone cube by tournament isomorphism, conductances count literal one-bit edges, ground all lowest-score classes, unit injection at unique transitive class.

Let D_i be the number of literal tilings of class i. Every class function lifts to a function on the cube, preserving unnormalized edge energy and norm weighted by D_i. Let P be orthogonal projection onto score-constant functions in this D-weighted inner product. This is the literal-tiling-weighted level mean; unweighted class means are a separate statistic.

## Schur complement and certificate without canonicalization

In an orthonormal basis after D-normalization, split grounded Laplacian into score/contrast blocks [A B^T; B C]. The injection is wholly in the score block. Exact projected solution satisfies
```
mu=(A-B^T C^-1 B)^-1 b,
nu=-C^-1 B mu.
```
Since every lifted contrast is mean zero on the cube, the cube spectral gap 2 gives C>=2I. But that need not directly control the difference of coarse and true score means because the other Schur complement can have small eigenvalues.

Here is an independent energy certificate. Use ANY score-constant voltage v with ground zero (e.g. the rounded exact level-contraction solution). If u is the actual class voltage, define
```
R_low=2 b^T v-v^T L v,
e=u-v.
R-R_low=e^T L e.
```
This is obtained by completing the quadratic variational objective, no residual sign assumption. For each literal tiling z outside the ground put r(z)=b_lit(z)-(L_cube v)(z). The injection is at the unique transitive tiling. On the ground one may prescribe r(z) arbitrarily since e vanishes there; choose these values so sum_z r(z)=0. For exact score Galerkin v the nonground sum is zero automatically and ground residual may be set to zero. For numerical v, balance the sum at one ground tiling. Pairing with the class-constant lifted error gives
```
E=e^T L e=<r,e>_cube.
```
By Cauchy–Schwarz in the nonconstant Fourier modes,
```
E <= B_F := (1/2^m) sum_{S!=empty} |hat r(S)|²/(2 |S|)
   <= (1/2) sum_z r(z)².
R_low <= R <= R_low + B_F.
```
Here hat r is the unnormalized Walsh transform. This is stronger than a minimum-eigenvalue estimate on the huge quotient. It does **not** require class canonicalization: for any class function e, summing literal residuals over a class gives the exact quotient residual in that pairing. Allowing all cube functions in the energy dual only enlarges the bound, whether or not class averaging commutes with the cube Laplacian.

Moreover the weighted within-level true-voltage residual satisfies
```
sum_i D_i |u_i-(Pu)_i|² <= B_F/2.
```
Indeed (I-P)u=(I-P)e and subtracting the global cube mean from e can only enlarge its squared residual relative to projection onto all level means. Poincaré with gap 2 gives the bound. For two classes i,j, the error of the difference after replacing them by their respective weighted level means is at most sqrt((1/D_i+1/D_j)*B_F/2). This provides a rigorous way to test individual inversions when the bound is sufficiently small, but does not imply local or aggregate monotonicity for arbitrary orders.

## Exact scaled integer replay at four through eight

Compute literal score levels by Gray-code degree updates, then their aggregate conductances by a cube scan. A small numerical Gaussian elimination supplies a candidate potential rounded to denominator Q=10^12, with ground zero. No numerical solution is trusted: calculate exact raw residual integers, verify L1 norm is below 2^53 so all additions in the Walsh transform are exactly represented, check zero constant term, accumulate Fourier squares in BigInt grouped by popcount. Round the final rational upper bound outward separately per level. The lower variational certificate uses exact integer level conductance and energy. Units of the following table are 10^-12.

|n|levels|lower R|upper gap B_F|upper R|
|--:|--:|--:|--:|--:|
|4|3|428571428571|2|428571428574|
|5|6|255715996965|21483077112|277199074078|
|6|9|108957132280|7857916292|116815048573|
|7|15|69810804699|3466788007|73277592707|
|8|21|48540328803|1769325729|50309654533|

At order eight, R>=.048540328803, R<=.050309654533. Compare the peer's fully solved .048600871835..., and note the actual gap from weighted level contraction is only about .000060543; our no-canonicalization certificate .001769326 is conservative, but improves the elementary residual bound .015827185 by nearly a factor nine. The within-level weighted squared residual is at most .000884663. Improving it further requires either better trial functions or retaining class-level variation, not presuming the full inverse from level means.

```js
function census(n){
let pairs=[];for(let y=0;y<n-2;y++)for(let x=n-1;x>=y+2;x--)pairs.push([x,y]);let m=pairs.length,N=1<<m,score=new Int32Array(N),deg=new Int32Array(n);
for(let i=1;i<n;i++)deg[i]++;
for(let[x,y]of pairs)deg[y]++;
function energy(){let t=0;for(let d of deg)t+=(2*d-(n-1))**2;return t}
score[0]=energy();let prev=0;for(let k=1;k<N;k++){let g=k^(k>>1),bit=31-Math.clz32(g^prev),[x,y]=pairs[bit],d=(g>>bit&1)?1:-1;deg[x]+=d;deg[y]-=d;score[g]=energy();prev=g}
let lev=[...new Set(score)].sort((a,b)=>a-b),idx=new Map(lev.map((v,i)=>[v,i])),D=lev.length,ord=new Uint8Array(N),count=new Float64Array(D);for(let k=0;k<N;k++){ord[k]=idx.get(score[k]);count[ord[k]]++}
let A=Array.from({length:D},()=>new Float64Array(D));
for(let z=0;z<N;z++)for(let i=0;i<m;i++){let a=ord[z],b=ord[z^(1<<i)];if(a!==b){A[a][a]++;A[a][b]--}}
let K=D-1,B=Array.from({length:K},(_,i)=>[...A[i+1].slice(1),Number(i===K-1)]);for(let i=0;i<K;i++){let v=B[i][i];for(let j=i;j<=K;j++)B[i][j]/=v;for(let z=0;z<K;z++)if(z!==i){let v=B[z][i];for(let j=i;j<=K;j++)B[z][j]-=v*B[i][j]}}
let Q=1000000000000, U=[0,...B.map(v=>Math.round(v[K]*Q))],raw=new Float64Array(N),rs=0,ground=-1;
for(let z=0;z<N;z++){let a=ord[z];if(a===0){if(ground<0)ground=z;continue}let rr=(a===D-1?Q:0);for(let i=0;i<m;i++)rr-=U[a]-U[ord[z^(1<<i)]];if(!Number.isSafeInteger(rr))throw Error("residual");raw[z]=rr;rs+=rr;if(!Number.isSafeInteger(rs))throw Error("total")}
raw[ground]=-rs;
let boundAbs=raw.reduce((s,x)=>s+Math.abs(x),0);if(!Number.isSafeInteger(boundAbs))throw Error("bounds");
for(let step=1;step<N;step*=2)for(let i=0;i<N;i+=2*step)for(let j=i;j<i+step;j++){let a=raw[j],b=raw[j+step];raw[j]=a+b;raw[j+step]=a-b}
if(raw[0]!==0)throw Error("mean");
let sums=Array(m+1).fill(0n);for(let h=1;h<N;h++){let pc=0,v=h;while(v){v&=v-1;pc++}let z=BigInt(raw[h]);sums[pc]+=z*z}
let den=BigInt(N)*BigInt(Q)**2n,ceil=(a,b)=>(a+b-1n)/b,scale=10n**12n,upper=sums.reduce((s,x,j)=>j?s+ceil(x*scale,den*2n*BigInt(j)):s,0n);
let en=0n;for(let i=0;i<D;i++)for(let j=i+1;j<D;j++)en+=BigInt(-A[i][j])*BigInt(U[i]-U[j])**2n;
let lower=(2n*BigInt(Q)*BigInt(U.at(-1))-en)*scale/BigInt(Q)**2n;
return {n,D,lower:String(lower),upperGap:String(upper),upperTotal:String(lower+upper+1n),rs,boundAbs};
}
for(let n of [4,5,6,7,8])console.log(census(n));
```

Archive: [Ihara cut/cycle split](https://github.com/eliottcassidy2000/math/commit/f9d3b386daaa9aaa047ff06ab2f6e60a4521417b) distinguishes the constrained gradient from the full graph space; [leverage certificate](https://github.com/eliottcassidy2000/math/commit/68ec4eb2d8ac5e393bb00a2d37947a8abad049fc) suggests a computable quadratic error rather than pointwise monotonicity; [Walsh degree decomposition](https://github.com/eliottcassidy2000/math/commit/09b4031f367f1691e2a7ef321fed903351ec61f1) is the local harmonic basis. The hypercube characters have Laplacian eigenvalues 2|S| by a direct one-bit-flip calculation. [Sparse wedge cut protection](https://github.com/eliottcassidy2000/math/commit/27e1ec24b04a87de35a604cbfe0242d7a93715c5) similarly separates a literal cut invariant from an isomorphism projection. No planar-dual reciprocity, all-order voltage monotonicity, or Hamilton descent theorem inferred.
