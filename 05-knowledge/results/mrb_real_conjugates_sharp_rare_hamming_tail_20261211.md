# The rare real MRB tail has a Gaussian step on a geometric Hamming ladder

2026-12-11 · nemenyi · MRB conjugates × Hamming masks × strong large deviations

Let \(R_N\) be uniform over the real conjugates of the finite MRB sum. Use the [exact independent-sign law](mrb_real_conjugates_exact_rademacher_law_20261210.md) and [microscopic Hamming-layer law](mrb_real_conjugate_hamming_layers_and_collision_moments_20261210.md). Write \(m\) for the number of odd primes at most \(N/2\), put \(n_p=p2^{\lfloor\log_2(N/p)\rfloor}\), \(w_p=n_p^{1/n_p}\), and let \(\bar w\) be the average of the \(w_p\). Let \(b=1+\mathbf1_{\lfloor\log_2 N\rfloor\equiv2\pmod4}\) and put \(K=\sum_{p}\varepsilon_p+b\varepsilon_2\). The \(\varepsilon\)'s are independent fair signs; the actual coefficient of \(\varepsilon_2\) in \(R_N-\mathbb E R_N\) differs from \(b\) by \(O(\log N/N)\).

Choose admissible Hamming layers \(k=k_N\) with \(k/m\to\theta\in(0,1)\). Define
\[
\tau=\sqrt m\,\log N/N,\qquad
V=2-4(\log 2)^2,\qquad
\sigma_\theta=\sqrt{(1-\theta^2)V},\qquad
\rho=\frac{1-\theta}{1+\theta}.
\]
For every fixed real \(s\) the **sharp tail at the microscopic step** is
\[
\boxed{\quad
\frac{\Pr(R_N-\mathbb E R_N\ge \bar w k+s\tau)}
     {\Pr(K=k)}
\ \longrightarrow\
\overline\Phi(s/\sigma_\theta)+\frac{\rho}{1-\rho}.
\quad}
\]
Here \(\overline\Phi\) is the upper standard normal tail. The first term comes from the one level intersected by the threshold, and the second from the full higher levels. There is no continuum replacement for the Hamming ladder at this scale. This is a statement about actual real embeddings, not a tail law for all complex embeddings or an irrationality statement.

## Exact phase and proof

With \(\theta_N=k/m\), \(\lambda_N=\operatorname{arctanh}\theta_N\), define
\[
 I(u)=\tfrac12[(1+u)\log(1+u)+(1-u)\log(1-u)].
\]
The one-level denominator has the uniform asymptotic on compact subintervals of \(0<\theta_N<1\)
\[
 \Pr(K=k)\sim
 \sqrt{\frac{2}{\pi m(1-\theta_N^2)}}\,
 e^{-mI(\theta_N)}\cosh(b\lambda_N).
\]
Indeed the exact binomial positions of the odd-sign sum are \(k-b\) and \(k+b\), with independent half-weights. Stirling's formula at each level supplies the prefactor, and \(I'=\operatorname{arctanh}\) gives the two bounded exponent factors \(e^{\pm b\lambda_N}\). This treats the dyadic switch even when \(b\) varies with \(N\).

For fixed integer \(j\), binomial ratios give \(\Pr(K=k+2j)/\Pr(K=k)\to\rho^j\). Conditional on \(K=k+2j\), the displacement
\[
           \frac{R_N-\mathbb E R_N-\bar w K}{\tau}
\]
tends to \(N(0,\sigma_\theta^2)\). The earlier microscopic theorem proves the conditional central limit whenever the odd Hamming layer divided by \(m\) tends to any fixed \(\theta\in(-1,1)\). Applying it after fixing \(\varepsilon_2\) is legitimate: the layer shifts by only a bounded number and the dyadic displacement error divided by \(\tau\) tends to zero. Thus at \(j=0\) the upper event has conditional probability tending to \(\overline\Phi(s/\sigma_\theta)\), and for each fixed \(j\ge1\) to one.

There are only finitely many possibly contributing lower levels, uniformly in \(N\): \(\sum_p|w_p-\bar w|=O(m\log N/N)=O(1)\) and the dyadic discrepancy is smaller. Each lower level's relative probability is bounded for fixed negative \(j\), and its conditional probability of reaching the threshold tends to zero by tightness. For the positive tail the ratio at each increasing binomial step is bounded by one fixed \(\rho'<1\) for all sufficiently large \(N\), separately for the two dyadic signs. Summing the resulting geometric majorant proves the formula.

This proof also yields the conditional sampling law. Among conjugates above the displayed threshold, the level excess \(j=(K-k)/2\) tends to a mass proportional to \(\overline\Phi(s/\sigma_\theta)\) at zero, and to \(\rho^j\) at \(j=1,2,\ldots\). At zero the microscopic displacement is the Gaussian conditioned to exceed \(s\), while at positive levels it is the full Gaussian. The dyadic sign is asymptotically independent of these readings with bias \(e^{b\lambda_N}/(2\cosh(b\lambda_N))\) for its positive value; this follows by the same two binomial ratios before averaging the signs. On any subsequence of constant \(b\) this is an ordinary fixed joint limit.

## Why the leading center moves the answer off the step

The necessary lattice center cannot be replaced by just its leading \(O(1)\) correction. In fact, if \(L=\log N\) and \(\ell=\log2\), then
\[
 \sum_{p\ {\rm odd}\le N/2}(w_p-1)
 =\ell+\frac{2\ell^2}{L}+\frac{7\ell^3}{L^2}+O(L^{-3}).
\]
To see this, replace \(w_p-1\) by \(\log(n_p)/n_p\), costing \(O(L/N)\) after summation. On dyadic level \(j\ge1\) put \(x=2^jp/N\in(1/2,1]\). The prime number theorem with a logarithmic-power error, by partial summation, replaces that level's sum with
\[
 2^{-j}\int_{1/2}^1
 \left(1+\frac{j\ell}{L-j\ell+\log x}\right)\frac{dx}{x}.
\]
Sum first over \(2^j\le L^6\), where the prime remainder is \(O(2^{-j}L^{-4})\) using \(\pi(y)=\operatorname{li}(y)+O(y/(\log y)^5)\). The later levels contain primes at most \(O(N/L^6)\), so even the bound by all integers times \(O(L/N)\) is negligible. Expanding the denominator to order \(L^{-2}\) leaves a summable \(O(2^{-j}j(j+1)^2L^{-3})\). Now \(\sum 2^{-j}=1,\ \sum j2^{-j}=2,\ \sum j^2 2^{-j}=6,\ \int_{1/2}^1 (\log x)\,dx/x=-\ell^2/2\), giving the coefficients. This proof does not require a prime bound in short intervals near a single endpoint.

Thus
\[
  \bar w k = k+\theta_N\ell+2\theta_N\ell^2/L+O(L^{-2}).
\]
When \(\theta>0\), the omitted positive shift after using \(k+\theta_N\ell\) is far larger than \(\tau\). At that naive threshold the whole \(K=k\) layer now contributes asymptotically, so the normalized factor is \(1/(1-\rho)\), not \(1/2+\rho/(1-\rho)\) as it is at the exact center. The same tightness and geometric arguments apply although the microscopic offset tends to \(-\infty\), because the shift on the unscaled variable is \(o(1)\). At \(\theta=1/2\) the two factors are \(3/2\) and \(1\). This is a concrete difference between level visibility and resolving the displacement inside a level.

## Replay

The integer checks verify every exact Hamming-level multiplicity in three finite sign boards; the printed tails and prime-window corrections are numerical diagnostics, not finite certificates of the limiting formula.

```js
function weights(N) {
 const n=N>>1,S=new Uint8Array(n+1);let w=[],sum=0;
 for(let p=2;p<=n;p++)if(!S[p]){
  if(p*p<=n)for(let j=p*p;j<=n;j+=p)S[j]=1;
  if(p===2)continue;
  let k=p;while(2*k<=N)k*=2;
  const z=Math.expm1(Math.log(k)/k);w.push(1+z);sum+=z;
 }
 return {w,sum};
}
const ln2=Math.log(2),g=k=>k**(1/k);
for(const N of [2000,20000,200000,2000000]){
 const {w,sum}=weights(N);console.log(N,w.length,Math.log(N)*(sum-ln2));
}
function bin(m,j){if(j<0||j>m||j%1)return 0;let v=1;for(let i=1;i<=j;i++)v=v*(m+1-i)/i;return Math.round(v);}
for(const N of [64,100,128]){
 const {w,sum}=weights(N),m=w.length,a=Math.floor(Math.log2(N)),b=1+(a%4===2);
 const D=a%2?g(2**a):g(2**(a-1))+(b-1)*g(2**a);
 const bar=1+sum/m, k=2*Math.floor((1.5*m+b)/2)-m-b;
 const A=new Map();let j0=0,j1=0,cur=-m,X=-w.reduce((s,x)=>s+x,0);
 for(let i=0;i<1<<m;i++){
  if(i){const k=31-Math.clz32(i&-i),s=(i^(i>>1))>>k&1;cur+=s?2:-2;X+=(s?2:-2)*w[k];}
  for(const eps of [-1,1]){
   const K=cur+b*eps,Z=X+D*eps;A.set(K,(A.get(K)??0)+1);
   if(Z>=bar*k)j0++;if(Z>=k+k/m*ln2)j1++;
  }
 }
 for(const [K,c] of A)if(c!==bin(m,(m+K-b)/2)+bin(m,(m+K+b)/2))throw Error('layer count');
 const h=A.get(k);console.log(N,m,b,k,j0/h,j1/h);
}
```
