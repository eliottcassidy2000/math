# Gilbreath's last alternating tail: every even modulus and a heat-trace scaling law

This extends [Shannon's dyadic tail test and exact artificial-noise law](shannon_gilbreath_dyadic_tail_folded_paths_exact_noise_20261212.md). It concerns the **free-sign relaxation on a given alternating row**, not its reachability from actual prime gaps.

## Nonunit targets do not create a cyclic sign obstruction

Let M be **any even modulus**, and consider an alternating even/odd incoming row, on a strip or an even cycle, with independent sign choices permitted. There is a free-sign two-step arrival at zero iff the intersection of the neighbor target sets is nonempty. The set for an even/odd pair e,o is {[o-e],[o+e]}, with [x]={x,-x} modulo M. Thus the test still takes O(number of sites) modular operations.

For a target odd k, put g=gcd(M,k), L=M/g. Before taking sign orbits, steps +k and -k traverse cycles of length L in each coset of <k>. Here g is odd and L is even. Negation fixes the coset 0 and pairs the other cosets. In the fixed coset the quotient is the path with representatives 0,k,...,(L/2)k. For a paired pair of cosets, the quotient is a whole L-cycle (one edge if L=2); choose either original coset for simultaneous representatives of every orbit. In all components this is an edge-lifting section. Consequently once all local target tests pass, a closed row always lifts coherently, even when k is not invertible. A section need not be tabulated: in the central coset divide by g, multiply by the inverse of k/g mod L, and take the folded index; on each paired coset use the residue mod g to choose the sign. All 1,530,910 parity-compatible edge checks at even M<=116 agreed with the explicit sections.

## Exact Robin spectrum for the artificial iid control

Now let M=4K be dyadic, K>=2, and sample independent uniform residues within the alternating parity classes at 2m sites on a cycle. In the notation of Shannon's formula, normalize the two-step weighted matrix by S=(K^2/4)B=J/8. Its off-diagonal entries are 1/4, interior diagonal 1/2 and endpoint diagonal 3/8. If P is the probability of accepting some target, write
\[
U_{K,m}=\frac{P}{K(4/K^2)^m}
 = \operatorname{tr}(S^m)-2^{-m-1}-(K-2)4^{-m}.
\]
For 1<=j<=K define theta_j in (0,pi) by
\[
 (K+1)\theta_j-2\delta(\theta_j)=j\pi,\qquad
 \delta(\theta)=\arctan\frac{\sin\theta}{2+\cos\theta}.
\]
These are all the eigenmodes. Their eigenvalues are \(\cos^2(\theta_j/2)\) and their eigenvectors at i=1,...,K are proportional to \(\sin(i\theta_j-\delta(\theta_j))\).

Indeed the diagonal correction imposes ghost values v_0=-v_1/2 and v_{K+1}=-v_K/2 on the standard interior recurrence. The left condition gives delta, the right gives quantization. Since delta'=(2cos(theta)+1)/(5+4cos(theta))<=1/3, the quantization function increases strictly from 0 to (K+1)pi. Consequently the modes are complete, and
\[
 \frac{j\pi}{K+1}\le\theta_j\le\frac{j\pi}{K+1/3}.
\]
Expansion delta(theta)=theta/3+O(theta^3) gives theta_j=j*pi/(K+1/3)+O_j(K^-4) for fixed j. In particular the effective length is K+1/3, not K or K+1.

## Three scales and a conditional profile

For fixed m>=1 and K tending to infinity, the trace Riemann sum is asymptotic to K binom(2m,m)/4^m, so the overlap subtraction matters:
\[
P\sim \bigl(\binom{2m}{m}-1\bigr)K^{2-2m}.
\]
For m growing with K, the following three regimes hold:
* If m tends to infinity and m=o(K^2), then \(U_{K,m}\sim K/\sqrt{\pi m}\).
* If \(m/K^2\to\tau\in(0,\infty)\), then
  \[
  U_{K,m}\to \sum_{j\ge1}e^{-\pi^2 j^2\tau/4}.
  \]
* If \(m/K^2\to\infty\), then \(U_{K,m}\sim\cos^{2m}(\theta_1/2)\), using the exact first angle for arbitrarily long times.

For the first of these use the angle bounds to squeeze by monotone Riemann sums of cos^(2m)(theta/2); the sum-integral error is bounded by a constant and the Gaussian integral gives K/sqrt(pi m). For the middle regime, the rescaled individual eigenvalues converge and are bounded by exp(-c*j^2) in the trace since cos^2(theta/2)<=exp(-theta^2/4). For the last, the angle bounds give theta_j^2-theta_1^2>=c*(j^2-1)/K^2 for j>=2 as K grows; monotonicity of tan then bounds eigenvalue ratios and makes their sum vanish. In each growing-m regime the two overlap terms are negligible relative to the displayed leading trace. For the last case, the second overlap term divided by the leading trace is bounded by K*exp(-c*m).

There is also a retained local observable. Condition on one fixed target and ask for the odd-site orbit rank i after division by that target. Exactly,
\[
\Pr(i\mid\text{this target})=(S^m)_{ii}/\operatorname{tr}(S^m).
\]
This follows by fixing the initial odd vertex in the cyclic product of edge weights. As K grows with m/K^2 -> tau>0, its macroscopic density is
\[
f_\tau(x)=
 \frac{2\sum_{j\ge1}e^{-\pi^2 j^2\tau/4}\sin^2(j\pi x)}
 {\sum_{j\ge1}e^{-\pi^2 j^2\tau/4}},\qquad 0<x<1 .
\]
For each fixed j the normalized eigenvector has squared values asymptotic to 2*sin^2(j*pi*x)/K along i/K->x. Dominated convergence applies to the spectral sum: for j<=K/2, the normalization sum of the sine squares is bounded below by cK (use the geometric sum bound 1/|sin(theta_j)| and the fixed first few modes); j>K/2 contribute exponentially little even after multiplying by K. When m/K^2 grows without bound the ground state gives the weak limiting density 2*sin^2(pi*x). Equivalently, for any bounded test function all the non-first-mode normalized spectral masses total o(1). The profile also holds on conditioning that the fixed target is unique: the overlap share relative to the single-target trace is negligible, by multiplication symmetry of the dyadic target orbits.

At tau=1 the limit of U is 0.084856695884..., versus 0.08703188, 0.08540232, 0.08499322 at K=64,256,1024 and m=K^2 (overlap below displayed precision). All of this is a control model, not a claim of this scaling for a prime wheel.

```js
const delta=t=>Math.atan2(Math.sin(t),2+Math.cos(t));
function theta(K,j){let a=0,b=Math.PI;for(let k=0;k<60;k++){const h=(a+b)/2;if((K+1)*h-2*delta(h)<j*Math.PI)a=h;else b=h;}return (a+b)/2;}
let mx=0,count=0;
for(let K=2;K<=96;K++) for(let j=1;j<=K;j++){
 const t=theta(K,j),e=Math.cos(t/2)**2,v=i=>Math.sin(i*t-delta(t));
 for(let i=1;i<=K;i++){const y=(i===1||i===K?3/8:1/2)*v(i)+(i>1?v(i-1)/4:0)+(i<K?v(i+1)/4:0);mx=Math.max(mx,Math.abs(y-e*v(i)));count++;}
}
console.log({maxResidual:mx,equations:count});
let rows=[];
for(const K of [64,256,1024]){const m=K*K, tr=Array.from({length:K},(_,i)=>Math.exp(2*m*Math.log(Math.cos(theta(K,i+1)/2)))).reduce((a,b)=>a+b,0);rows.push([K,tr]);}
const ht=Array.from({length:15},(_,i)=>Math.exp(-(Math.PI**2)*(i+1)**2/4)).reduce((a,b)=>a+b,0);
console.log({rows,ht});
function audit(M) {
 let checks=0;
 for(let k=1;k<M;k+=2){
  const g=(function gcd(x,y){return y?gcd(y,x%y):x})(M,k),L=M/g, fold=x=>Math.min(x,(M-x)%M);
  const v=Array.from({length:M/2+1},(_,a)=>{
    if(a%g) return a%g<=g/2?a:(M-a)%M;
    for(let j=0;j<=L/2;j++)if(fold((j*k)%M)===a)return (j*k)%M;
    throw Error([M,k,a]);
  });
  for(let a=0;a<v.length;a++)for(let b=0;b<v.length;b++){
    if(a%2===b%2)continue;
    const ds=[(a-b+M)%M,(a+b)%M].map(fold);
    if(ds.includes(fold(k))!==(fold((v[a]-v[b]+M)%M)===fold(k)))throw Error([M,k,a,b]);
    checks++;
  }
 }
 return checks;
}
let c=0;for(let M=2;M<=116;M+=2)c+=audit(M);console.log({allEvenEdges:c});
```
