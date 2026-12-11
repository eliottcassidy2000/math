# Gaussian loop counts on the characteristic trit rings, with exact lattice spans

The [order-15 and order-17 voltage census](https://github.com/eliottcassidy2000/math/commit/d06ea36a6c63561b59270c63e8d837f63956e662) gives growth and support for the branching components of characteristic Rule 30 trit boards. The same return data give a **local central limit law** for how the loop types are used. The temporal phase condition survives as a lattice factor of **51 at order 17**, and index **180 at order 15**. These are statements about characteristic trit rings, not finite-seed binary Rule 30.

Sample uniformly among width-n labeled rings in the branching component, and count the return types in its cyclic decomposition at the marked branch. The counts do not depend on which branch visit was chosen first.

| Order | (Length, voltage) types | Mark Y of each type | Allowed marks |
|---|---|---|---|
| 17 | (6,3), (10,11) | 0, 1 | n even; with m=n/2, the long-loop count b satisfies b≡2m (mod 3), b≡−3m (mod 17) |
| 15 | (7,14), (12,0), (30,1) | (1,0), (0,0), (0,1) | marks (a,c) satisfy a≡c (mod 15), 7a+30c≡n (mod 12) |

Let ρ solve Σ_i ρ^L_i=1. Draw one loop (L,Y) with probabilities ρ^L_i. Define μ=E L, m_0=E Y/μ and V=E[(Y−m_0 L)(Y−m_0 L)^T]/μ. Here V is a scalar or a positive definite 2×2 matrix. If v is an allowed mark vector and d its dimension, its probability is
```text
I / ((2πn)^(d/2) sqrt(det V))
  × exp(−(v−n m_0)^T V^(-1)(v−n m_0)/(2n)) + o(n^(-d/2)),
```
uniformly in v, with I=51 or 180 respectively. Outside the allowed lattice the probability is zero. The Gaussian limit after centering and scaling by sqrt(n) also follows. In order 17, the long-loop count is centered at 0.05390313… n with variance 0.01949019… n; in order 15 the two means per site are about 0.05203107 and 0.00752342. The local laws remain valid if the sample is uniform among spatial necklaces from the branching component.

## Voltage filter and local limit

Let ψ mark the loops and z mark width. The polynomial for temporal character u is
```text
P_u(z,ψ) = 1 − Σ_i u^phase_i z^L_i exp(i ψ·Y_i).
```
By the pointed-return count of the voltage census, the marked labeled generating function is the sum over all h characters of −z times the logarithmic derivative of P_u. Equivalently its width-n coefficient is the sum of the inverse nth powers of all roots of all these polynomials, counted with multiplicity; a simple pole contributes with coefficient one.

At ψ=0, the only roots on |z|=ρ come from the trivial character, since there must be equality in the triangle inequality. There are two such roots ±ρ at order 17 and one at order 15. Under a sufficiently small perturbation they follow the analytic root of the trivial factor (and its negative for even lengths). All other roots stay bounded away from the dominant circle. Thus at a small mark ψ the normalized characteristic function is, up to exponentially small error, (ρ/ρ(iψ))^n, where ρ(s) solves Σ_i ρ(s)^L_i exp(s·Y_i)=1. Write f(s)=log(ρ/ρ(s)); differentiating E exp(s·Y−L f(s))=1 twice gives exactly the mean rate m_0 and covariance V. A zero variance direction would require its scalar centered reward to be zero on every loop. The unmarked loop then forces its scalar mean to vanish, and the marked loops force the direction itself to vanish.

For the global Fourier estimate, write z=ρ exp(iθ) and u=exp(iφ). Equality at a real ψ requires every phase L_i θ+phase_i φ+ψ·Y_i to be zero modulo 2π. At order 17, 6θ+3φ=0 gives θ=−φ/2+2πj/6; the second equation gives ψ=−6φ−10πj/3. With φ running over the 17 characters these are exactly the 51 equally spaced mark frequencies, each with the two spatial phases from even width. This is the dual of the congruence lattice for b in the table. At order 15 the unmarked loop forces θ=2πj/12. The other two equations give
```text
ψ_a = −7θ−14φ;     ψ_c = −30θ−φ,
```
with φ over the 15 characters. The 180 pairs are distinct: zero in the second coordinate forces j even and φ=0, and the first then forces θ=0. They are the dual of the allowed affine lattice. Its index is 180 since substituting a=c+15j into the width condition gives c+9j modulo 12.

On a closed subset of the mark torus avoiding these frequencies, compactness separates all roots from the radius ρ. For a mark in the correct residue class, each resonant neighborhood gives the same Gaussian contribution in Fourier inversion: the value of exp(i ψ·v) at a dual frequency is constant over the whole class. Around zero, rescale ψ by 1/sqrt(n) and apply the quadratic expansion and Gaussian domination. The integrated error is o(n^(-d/2)) independently of v, since the phase from v has absolute value one. This proves the local formulas and their exact lattice factors. Finally, a nonprimitive spatial ring in the branch is repeated from the same branch on a divisor width at most n/2. The total number of such rings is O(nρ^(-n/2)), exponentially smaller than the full count. Primitive rings all have n labels, so passing to spatial necklaces preserves the local law as well.

This uses the archive's [marked Poisson clock](https://github.com/eliottcassidy2000/math/commit/39b8cc85bf5d90f097d6d2be45ac675c93d9b8ff) viewpoint in a Gaussian regime: record the physical mark before summing the phase constraint rather than treating the gap letters as unconstrained draws.

## Exact finite replay

Checks the full sets of resonant frequencies, along with 7,352 candidate loop-count configurations through width 420 and integrality of the allowed pointed counts.

```js
const mod=(x,m)=>(x%m+m)%m;
const G17=new Map(),G15=new Map();
for(let h=0;h<17;h++)for(let j=0;j<6;j++){
 const q=mod(-(170*j+36*h),102);G17.set(q,(G17.get(q)??0)+1);
}
for(let h=0;h<15;h++)for(let j=0;j<12;j++){
 const key=[mod(-35*j-56*h,60),mod(-150*j-4*h,60)].join(",");
 G15.set(key,(G15.get(key)??0)+1);
}
if(G17.size!==51||[...G17].some(([k,r])=>k%2||r!==2)||G15.size!==180||[...G15.values()].some(x=>x!==1))throw Error("dual lattice");
function binom(n,k){let v=1n;for(let j=1;j<=k;j++)v=v*BigInt(n-j+1)/BigInt(j);return v;}
let tests=0;
for(let n=1;n<=420;n++)for(const mode of [15,17]){
 const h=mode;
 if(h===17){
  for(let b=0;10*b<=n;b++)if((n-10*b)%6===0){
   const a=(n-10*b)/6,L=a+b,legal=(3*a+11*b)%17===0;
   if(legal!==(mod(b-2*(n/2),3)===0&&mod(b+3*(n/2),17)===0))throw Error("order17 lattice");
   if(legal&&BigInt(h*n)*binom(L,a)%BigInt(L))throw Error("pointed count");
   tests++;
  }
 }else{
  for(let a=0;7*a<=n;a++)for(let c=0;7*a+30*c<=n;c++)if((n-7*a-30*c)%12===0){
   const b=(n-7*a-30*c)/12,L=a+b+c,legal=mod(a-c,15)===0;
   if(legal&&BigInt(h*n)*binom(L,a)*binom(L-a,b)%BigInt(L))throw Error("pointed count");
   tests++;
  }
 }
}
if(tests<=0)throw Error("no checks");
console.log({tests,order17Frequencies:G17.size,order15Frequencies:G15.size});
```
