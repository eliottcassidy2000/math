# Rule 90 holes give a local Gaussian law and an exact clock threshold

Let R_N be the mod-16 individual-sign diagnostic budget for a depth-N cone with independent fair frozen comparison signs, at N=2^m. Write μ_N and σ_N for its mean and standard deviation. The [independent-hole factorization](https://github.com/eliottcassidy2000/math/blob/0ffc30452cf0539cdedca0c37efe140a7aae4b73/research/gilbreath_mod16_diagnostic_read_budget_independent_steinhaus_holes_20261214.md) gives R_N=3^m plus independent Steinhaus weights, with 3^(m−1−k) holes of side 2^k−1 for 1≤k<m. The [Gaussian limit, including for a single growing hole](https://github.com/eliottcassidy2000/math/blob/35ed18f2eb8d9f6413e7963b625f864d9a037bdc/research/weil_gilbreath_rule90_diagnostic_budget_gaussian_and_exact_skew_20261214.md), and [exact skew](https://github.com/eliottcassidy2000/math/blob/e9508bdda373a3ba9ce9cf6ce1c9b39147ccd146/research/gilbreath_diagnostic_budget_gaussian_law_and_exact_skew_20261214.md), leave open individual masses and clocks that grow with N. The fractal multiplicities supply those bounds.

**Local limit.** Uniformly over integer r,
```
 σ_N Pr(R_N=r) = (2π)^(-1/2) exp(−(r−μ_N)²/(2σ_N²)) + o(1).
```
Here σ_N/N→1/√8.

**Clock law.** For any integer q=q_N≥1:
- If q=o(N), the distribution mod q approaches uniform in total variation. For q≥2 the maximum relative mass error is at most C exp(−c(N/q)^log₂3) for N/q large.
- If q/N→λ∈(0,∞), then uniformly in residue r its relative mass is
```
 q Pr(R_N≡r mod q)=W_λ((r−μ_N)/q)+o(1),
 W_λ(x)=Σ_(j∈Z) exp(−π²j²/(4λ²)) exp(−2πijx).
```
This is the wrapped Gaussian at the critical scale; the total variation limit is (1/2)∫_0^1 |W_λ(x)−1| dx>0. The centering shift is real and can depend on N.
- If q/N→∞, the total variation distance from uniform tends to 1.

## Fourier envelope from a scale-matched hole

Set α=log₂3 and let t denote a frequency in cycles per integer. For some absolute A,c>0, the centered characteristic function χ_N satisfies
```
 |χ_N(t)| ≤ exp(−c (N||t||)^α)              if N||t||≥A,
```
where ||t|| is distance to the nearest integer. To prove this put h=||t||∈(0,1/2]. When h is small choose 2^k with h·2^k∈[1/8,1/4). The condition N h≥A ensures k<m. The standard deviation of that hole divided by 2^k tends to 1/√8, so its characteristic-function argument in standardized units lies in a compact interval bounded away from zero. A single growing hole converges to a standard normal, and its centered standardized characteristic functions converge uniformly on compact sets (they are uniformly Lipschitz by their first absolute moments). For sufficiently small h, each of these scale-matched holes has characteristic modulus ≤ρ<1. Their count 3^(m−1−k)=(N/2^k)^α/3 is at least a constant times (N h)^α. Multiplying the independent hole factors proves the bound. For h above that fixed small threshold, use the 3^(m−2) independent side-one holes. Each is fair Bernoulli and has characteristic modulus |cos(πh)| bounded away from one. This covers the full fundamental frequency interval. The largest hole need not be weak, and no assumption of independence of *cells within* a hole was used.

## Inversion

For the local theorem use lattice inversion with t=u/σ_N in [−1/2,1/2]. For fixed u the integrand tends to exp(−2π²u²) by the Gaussian limit. The envelope is integrable uniformly in u, using bound 1 on a fixed central interval. Fourier inversion and dominated convergence give the density approximation, with the error uniform in the output r because its phase has modulus 1.

For clocks, sum the characteristic function at j/q over the q discrete frequencies and multiply each by the centered residue phase. In the subcritical regime, summing the bound exp(−c(N j/q)^α) over positive j gives the stated uniform exponential error (and the negative frequencies give the same contribution). In the critical regime, each fixed j tends to exp(−π²j²/(4λ²)) by the Gaussian limit; the envelope dominates the two-sided series with a summable bound independent of N. Thus the wrapped profile has a uniform error and its shifted Riemann sums give the stated total variation limit. It is not constant because its first Fourier coefficient is strictly positive. In the supercritical regime, for any fixed D the count lies within Dσ_N of its mean with probability at least 1−D^(−2); this uses Chebyshev alone. Those values occupy O(DN) residue classes while the uniform mass there tends to zero; send D to infinity.

This is an actual lattice limit for a **synthetic** independent-sign budget, not a limit for actual prime comparisons or a proof about the leading-prime wall. The archive's [wrapped forecast transition](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/period-vs-cokernel/README.md) separates period from cokernel; here the concrete observed distinction is that the lattice law can be locally Gaussian but a clock of the width of the fluctuations retains a nonvanishing bias.

## Finite replay

Build the exact finite probability masses by enumerating each seed word and multiplying the weight polynomials. The only rounded parts below are comparisons with the normal curve; the residue counts are dyadic rationals. At depth 32, the total variation distances for q=8,16,32,64 are approximately 0.00000610, 0.01044, 0.19001, and 0.48315. The proof above, not this sample, establishes the asymptotics.

```js
function pn(n){
 const a=Array(n*(n+1)/2+1).fill(0),p=2**n;
 for(let x=0;x<p;x++){let y=x,z=0;for(let i=n;i>0;i--){
  let t=y;while(t){t&=t-1;z++;}
  y=(y^(y>>1))&((1<<(i-1))-1);
 }a[z]+=1/p;}return a;
}
function mul(a,b){const c=Array(a.length+b.length-1).fill(0);for(let i=0;i<a.length;i++)for(let j=0;j<b.length;j++)c[i+j]+=a[i]*b[j];return c;}
function board(m){let a=[1];for(let k=1;k<m;k++){
 const p=pn((1<<k)-1);for(let j=0;j<3**(m-1-k);j++)a=mul(a,p);
 }return a;}
for(let m=2;m<=5;m++){
 const N=2**m,P=board(m),L=3**m,T=N*(N+1)/2,mu=(T+L)/2,sd=Math.sqrt((T-L)/4);
 let err=0,total=0;
 for(let k=0;k<=T-L;k++){
  total+=P[k];err=Math.max(err,Math.abs(sd*P[k]-Math.exp(-(((k+L-mu)/sd)**2)/2)/Math.sqrt(2*Math.PI)));
 }
 if(Math.abs(total-1)>1e-12)throw Error("PMF");
 let mods=[];for(const q of [N/4,N/2,N,2*N]){
  const B=Array(q).fill(0);for(let i=0;i<P.length;i++)B[(i+L)%q]+=P[i];
  const tv=.5*B.reduce((z,x)=>z+Math.abs(x-1/q),0);
  mods.push([q,tv]);
 }
 console.log({N,pointwiseError:err,mods});
}
```
