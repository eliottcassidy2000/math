# The distance to the even tournament locus is an antiperiodic walk area

**Proved.** Choose a locally transitive tournament *isomorphism class* uniformly at random at even order n. Let D be its intrinsic distance to the near-regular locus. Then
\[
 \frac{2D}{n^{3/2}}\Longrightarrow
 A=\int_0^1|B(t)-B(1)/2|\,dt
\]
with convergence of every fixed moment, for standard Brownian motion B. This is not the ordinary Brownian bridge area: its endpoints are opposites, and every height has variance 1/4. The limiting mean and variance are
\[
 {\mathbb E}A=\frac1{\sqrt{2\pi}},\qquad
 {\rm Var}(A)=\frac3{16}-\frac1{2\pi}.
\]
An exact finite weighted Burnside formula and an Airy expansion for the limit follow below. The geometric input is [Riemann's gate distance formula](https://github.com/eliottcassidy2000/math/commit/600c494db40f1be6a5126172c0106479fadc3270). The reflection trace is inspired by Hadamard's radial strip count on completions, but here the walk is on the full source word and counts area rather than maximum height.

## Exact finite generating polynomial

Let \(J\) reflect the integer heights and \(T_d(z)\) on the integers \([-d/2,d/2]\) have entry \(z^{|v|}\) from \(u\) to \(v\) when \(|u-v|=1\), and zero otherwise. Then over the unmarked classes at order n,
\[
 \sum_{\mathcal C} z^{2D(\mathcal C)}
 =\frac{z^{-n/2}}{2n}
   \sum_{\substack{u\mid n\\u\ {\rm odd}}}
      \varphi(u)\operatorname{tr}\!\left(J\,T_{n/u}(z^u)^{\,n/u}\right).
\]
Indeed a marked binary word of length d gives a walk with steps ±1, height \(U_i=W_i-W_d/2\) and \(U_d=-U_0\). Every such walk has \(|U_i|\le d/2\): the total of the first i steps and of the remaining steps have magnitudes at most i and d−i, and their half-difference is \(U_i\). The gate formula is \(2D=\sum_{i=1}^d|U_i|-d/2\). Reflection in the trace imposes precisely the final height condition, and the transition weights sum the area.

By weighted Burnside for the order-2n twisted rotation, a subgroup imposing period d in the antiperiodic word contributes only when \(d=n/u\) with u odd (its ordinary doubled period is 2d). Here d is a permitted smaller antiperiod length, not necessarily the minimal one. There are \(\varphi(u)\) rotations with this fixed set. Each such word concatenates u copies of the little word, complementing alternate copies. Since u is odd its total signed step sum is the original little total; the heights alternate between the little walk and its negative. Thus the area and distance both multiply by u. This proves the formula.

For uniform **marked** words at \(n=2k\), each \(U_i\) distributes as \(k-\operatorname{Bin}(2k,1/2)\) by twisted-rotation symmetry. Consequently the exact marked mean is
\[
 {\mathbb E}_{\rm word}D=k^2 4^{-k}\binom{2k}{k}-k/2
\]
by telescoping the binomial first absolute deviation. Uniform unmarked law differs from uniform-word orbit law by \(O(n\,2^{-2n/3})\) in total variation: a non-full orbit has an odd repetition u≥3 and there are at most \(n 2^{n/3}\) words of this kind. The proportion of exceptional orbits has the same order up to a factor \(O(n)\), by the weighted Burnside bound \(\sum_{u\ge3,u\mid n}\varphi(u)2^{n/u}\le n 2^{n/3}\). In particular this distinction does not affect the following asymptotic results.

## Scaling and moments

Donsker's theorem applied to the marked iid word gives \(n^{-1/2}U_{\lfloor nt\rfloor}\Rightarrow B(t)-B(1)/2\) in the linearly interpolated version. The Riemann sums of absolute height converge by continuity, and the removed n/2 in the formula for 2D is negligible at scale \(n^{3/2}\). The random walk maximum bound gives uniform moments of every order for the rescaled area; the exponentially small orbit correction, with deterministic \(D=O(n^2)\), preserves these statements.

The Gaussian process \(X_t=B(t)-B(1)/2\) has \(\operatorname{Var}X_t=1/4\) and correlation \(1-2|s-t|\). Thus the mean is \(1/\sqrt{2\pi}\). For the variance, the bivariate absolute-normal covariance at correlation r and variance 1/4 is
\[
 (2\pi)^{-1}\bigl(\sqrt{1-r^2}+r\arcsin r-1\bigr).
\]
Integrating over both times, symmetry in the lag reduces it to the integral of this expression for \(0\le r\le1\). The first two integrals are \(\pi/4\) and \(\pi/8\), giving the stated variance.

## Airy formula for the limit

For \(\lambda>0\) let \(K_\lambda\) be the time-one heat kernel of \(-\tfrac12\partial_x^2+\lambda|x|\). By Feynman–Kac, the required Laplace transform is
\[
 {\mathbb E}e^{-\lambda A}=2\int_{\mathbb R}K_\lambda(1,x,-x)\,dx .
\]
Indeed the conditional bridge of X given \(X_0=x\) is an ordinary unit bridge from x to −x, and the density of \(X_0\) is \(2(2\pi)^{-1/2}e^{-2x^2}\), twice the free heat kernel between these endpoints. For the classical Airy/Feynman–Kac method on Brownian areas see [Perman and Wellner](https://sites.stat.washington.edu/jaw/JAW-papers/jaw-perman-96-AAP.pdf); the reflected endpoint trace is the particular boundary condition here.

The integral is the heat trace with reflection inserted. Even eigenfunctions have Neumann condition at zero, odd ones Dirichlet. If \(a'_j,a_j>0\) are the positive magnitudes of the negative zeros of \(\mathrm{Ai}'\) and \(\mathrm{Ai}\), respectively, solving the half-line linear-potential equation and reflecting gives
\[
 {\mathbb E}e^{-\lambda A}
 =2\sum_{j\ge1}\left(e^{-2^{-1/3}\lambda^{2/3}a'_j}
                    -e^{-2^{-1/3}\lambda^{2/3}a_j}\right).
\]
Both series converge absolutely for \(\lambda>0\).

## Exact check

The function below verifies the whole finite area polynomial against direct orbit enumeration for every even order through 12, rather than just the counts at \(z=1\).

```js

const rows=[];
for(let n=2;n<=12;n+=2){
 const k=n/2, mask=(1<<n)-1, rot=x=>(x>>1)|((1-(x&1))<<(n-1));
 const seen=new Set(), exact=new Map(), pred=new Map();
 function dist(x,l){
  let w=0;for(let j=0;j<l;j++)w+=2*((x>>j)&1)-1;
  let u=-w/2,A=0;
  for(let j=0;j<l;j++){u+=2*((x>>j)&1)-1;A+=Math.abs(u);}
  return (A-l/2)/2;
 }
 const inc=(m,z,u)=>m.set(z,(m.get(z)||0)+u);
 for(let x=0;x<=mask;x++)if(!seen.has(x)){
  let y=x;do{seen.add(y);y=rot(y);}while(y!==x);inc(exact,dist(x,n),1);
 }
 const gcd=(a,b)=>b?gcd(b,a%b):a;
 for(let u=1;u<=n;u+=2)if(n%u===0){
  const d=n/u,phi=Array.from({length:u},(_,i)=>i).filter(i=>gcd(i,u)===1).length;
  for(let a=-d/2;a<=d/2;a++){
   let dp=new Map([[a,new Map([[0,1]])]]);
   for(let j=0;j<d;j++){
    const z=new Map();
    for(const [b,m] of dp)for(const c of [b-1,b+1])if(Math.abs(c)<=d/2){
     if(!z.has(c))z.set(c,new Map());
     for(const [v,count] of m)inc(z.get(c),v+Math.abs(c),count);
    }dp=z;
   }
   for(const [v,count] of (dp.get(-a)||[]))inc(pred,u*(v-d/2)/2,phi*count);
  }
 }
 if(exact.size!==pred.size||[...exact].some(([d,j])=>2*n*j!==pred.get(d)))throw Error(n);
 rows.push([n,[...exact.values()].reduce((a,b)=>a+b,0),Math.max(...exact.keys())]);
}
return rows;
```
