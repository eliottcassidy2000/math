# Erdős #40: optimal digit tensorization fails at every output order above two

**PROVED.** For every real \(r>2\), tensoring *globally optimal* one-digit laws fails to minimize the \(r\)-th output moment of two-summand addition on sufficiently many carry-free binary digits. This holds even when the one-digit optimizer is biased. The improvement persists exponentially for unweighted finite subsets of the ternary box at square-root cardinality. The statement concerns fixed output moments in a restricted model, not bounded peak multiplicity in [Erdős #40](https://www.erdosproblems.com/40).

Write \(F_r(\nu)=\sum_s(\nu*\nu(s))^r\), with addition in ordinary integer digits and no carry. The [third-moment construction](heraclitus_digit_third_output_moment_tensorization_counterexample_20261211.md) gives a fair three-digit example, and its fair-product Hessian already has a negative direction for every \(r>2\). What remained was to beat the genuinely optimal one-digit product after the fair coin ceases to minimize, and to transfer every real exponent to actual finite sets.

## 1. Solve the one-digit bias first

Write the probabilities as \(p\ge q=1-p\) and \(x=p/q\ge1\). Reflection recovers the other half of the simplex. The moment is \(p^{2r}+(2pq)^r+q^{2r}\). A global minimizer is interior, since the endpoint gives one and the fair coin gives less than one. The sign of the derivative in \(p\) is the sign of
\[
 g_r(x)=(x/2)^r-x(1/(2x))^r-\frac{x-1}{2}.
\]
Here \(g_r(1)=0\), \(g_r'(1)=2^{-r}(2r-1)-1/2\), and \(g_r''(x)=2^{-r}r(r-1)(x^{r-2}-x^{-r-1})>0\) for \(r>2,\ x>1\). Also \(g_r(2)=1/2-2/4^r>0\). Thus if \(2^{r-1}\le2r-1\), the unique minimizer is fair. Otherwise there are precisely two reflected biased minimizers, and \(x\) for the one on this half is the unique root of \(g_r\) in \((1,2)\). In particular any optimum has its larger probability less than \(2/3\).

## 2. A centered parity mode at the biased optimum

Let the baseline digit be \(\pi=(p,q)\), and put \(\psi(0)=q,\ \psi(1)=-p\); this contrast is centered under \(\pi\). For two independent baseline digits \(X,Y\), let \(s=X+Y\) and define
\[
 A_s=\mathbb E[\psi(X)\mid s],\qquad B_s=\mathbb E[\psi(X)\psi(Y)\mid s].
\]
Their three entries are \(A=(q,(q-p)/2,-p)\), \(B=(q^2,-pq,p^2)\). Put \(a_s=\Pr(X+Y=s)\), \(Z=\sum_s a_s^r\), and use the tilted three-state law with weights \(a_s^r/Z\). Let \(A_2=\mathbb E_{\mathrm{tilt}}A_s^2>0\) and \(B_1=\mathbb E_{\mathrm{tilt}}B_s\). Stationarity in one digit is precisely \(\mathbb E_{\mathrm{tilt}} A_s=0\).

On \(k\) digits use the normalized nonnegative perturbation \(\nu_t(v)=\pi^{\otimes k}(v)[1+t\prod_i\psi(v_i)]\) for sufficiently small \(t\). It preserves every proper coordinate marginal. In output coordinates its ratio to the baseline output law is exactly \(1+2t\prod A_s+t^2\prod B_s\). The coefficient of \(t^2\) in \(F_r(\nu_t)/Z^k\) is
\[
 r\left[B_1^k+2(r-1)A_2^k\right].
\]
These are also the diagonal quadratic coefficients for all centered product contrasts at the optimum, with \(k\) the number of marked coordinates: for different marked sets any mixed coefficient contains a coordinate contributing \(\mathbb E_{\mathrm{tilt}} A_s=0\).

Put \(C=(2pq)^r\). The output state \(s=1\) is the only one where \(A_s^2-B_s\ne0\), and its value there is \(1/4\). Hence \(B_1=A_2-C/(4Z)\). Using \(g_r(x)=0\) gives
\[
 \frac{ZA_2}{C}=\frac{p-q}{4}+p(2x)^{-r}<\frac18 .
\]
Indeed, after multiplying by four and replacing \((2x)^{-r}\) by the strictly larger \((2x)^{-2}\), the bound reduces to \((x-1+1/x)/(x+1)\le1/2\) on \(1\le x\le2\), equivalent to \((x-1)(x-2)\le0\).

Thus \(\lambda=-B_1/A_2>1\) at **every** one-digit optimum. The coefficient is strictly negative exactly for odd \(k\) with \(\lambda^k>2(r-1)\). Choose one such \(k\) and nonzero \(t\) small. Then \(F_r(\nu_t)<Z^k\). This beats every product law on the block: a product moment is a product of its individual moments, which are all at least \(Z\). Reflections of individual digits do not change the argument. The minimum negative-curvature order is the first odd integer strictly above \(\log(2(r-1))/\log\lambda\). As \(r\downarrow2\), the optimizer is fair and \(\lambda=2^{r-1}-1\), so this order is asymptotic to \(1/[2(r-2)]\). As \(r\to\infty\), the biased root tends to \(2\): \(g_r\) is negative at every fixed \(1<x<2\) for large \(r\). Then \(ZA_2/C\to1/12\), \(\lambda\to2\), and the order is asymptotic to \(\log_2 r\). These are local instability thresholds, not a classification of the global correlated minimizers.

## 3. Unweighted sets for real \(r>2\), including strong one-digit bias

Fix the perturbed \(k\)-block \(\nu=\nu_t\) with \(f=F_r(\nu)<Z^k\). It is positive on the whole binary box. Also \(f>3^{-k(r-1)}\) by strict Jensen: the output law is not uniform, since its one-digit marginal is \((p^2,2pq,q^2)\). Taking \(t\) small keeps the Shannon entropy \(H(\nu)>k\log\sqrt3\), since the least one-digit entropy on the allowed range \(1/2\le p<2/3\) is bounded below by \(H(2/3)=\log 3-(2/3)\log2>\log\sqrt3\).

Take \(b\) blocks, \(N=3^{kb}\), \(K=\sqrt N\), and \(\mu=\nu^{\otimes b}\). The small-entropy-cost step is to discard the atypically **large atoms** of this product, not to require its largest atom to fit the sampling rate. Retain the words with \(-\log\mu(v)\ge b(H(\nu)-\delta)\), where \(0<\delta<H(\nu)-k\log\sqrt3\), and normalize to get \(\mu_b\). The retained \(\mu\)-mass is \(1-o(1)\) by the law of large numbers. In particular \(K\max_v\mu_b(v)<1\), and pointwise domination after normalization gives \(F_r(\mu_b)\le(1+o(1))f^b\).

Include each word independently with probability \(K\mu_b(v)\) and encode with ternary digit weights. For each sum, its unordered distinct-input representations use disjoint pairs of words, so the included-pair count \(Z_s\) is a sum of independent Bernoulli variables with mean \(\ell_s\le K^2(\mu_b*\mu_b)(s)/2\). For real \(r>2\), \(\mathbb E Z_s^r\ll_r\ell_s^r+\ell_s\): for \(\ell_s\le1\), bound by the integer moment of order \(\lceil r\rceil\) and expand in falling factorials, each bounded by \(\ell_s^j\); for \(\ell_s\ge1\), use the same expansion followed by the power-mean inequality. There is at most one diagonal point per sum, whose expectation sums to \(K\). Thus for ordered representations,
\[
 \mathbb E\sum_s r_A(s)^r\ \ll_r\ K^{2r}F_r(\mu_b)+K^2+K.
\]
The lower-order terms are exponentially smaller than \(K^{2r}f^b\) because \(f>3^{-k(r-1)}\). The size has mean \(K\) and variance at most \(K\). A constant-factor Markov bound and size concentration therefore give sets \(A\subset[0,N)\) with \(|A|\sim\sqrt N\) and \(\sum_s r_A(s)^r/|A|^{2r}\ll_r f^b\). Since \(f/Z^k<1\), this beats the putative optimal-digit product bound by an exponential factor. It does not bound the peak of these examples or contradict the collision tensorization at \(r=2\).

## Exact replay

The script checks the quadratic coefficient via actual integer convolution for four rational biases, five marked dimensions and seven integer powers (140 checks, 5,456 ordered input-pair additions). This checks the tensor calculation, not the analytic inequalities for real \(r\).

```js
const ck=x=>{if(!x)throw Error("mismatch")};
let tests=0,pairAdds=0;
for(const [P,Q] of [[1n,1n],[2n,1n],[3n,2n],[7n,5n]])
 for(let k=1;k<=5;k++){
 const v=2**k,z=3**k, digit=[],mu=[], f=[];
 for(let i=0;i<v;i++){
  let a=1n,b=1n,s=0;for(let j=0;j<k;j++)if(i>>j&1){a*=Q;b*=-P;s+=3**j;}else{a*=P;b*=Q;}
  digit[i]=s;mu[i]=a;f[i]=a*b;
 }
 const A=Array(z).fill(0n),B=A.slice(),C=A.slice();
 for(let i=0;i<v;i++)for(let j=0;j<v;j++){const s=digit[i]+digit[j];A[s]+=mu[i]*mu[j];B[s]+=mu[i]*f[j];C[s]+=f[i]*f[j];pairAdds++;}
 const a=[P*P,2n*P*Q,Q*Q],b=[P*P*Q,P*Q*(Q-P),-P*Q*Q],c=[P*P*Q*Q,-2n*P*P*Q*Q,P*P*Q*Q];
 for(let r=2n;r<=8n;r++){
  const u=a.reduce((s,x,i)=>s+x**(r-2n)*b[i]**2n,0n), w=a.reduce((s,x,i)=>s+x**(r-1n)*c[i],0n);
  const direct=A.reduce((s,x,i)=>s+x**(r-1n)*C[i]+2n*(r-1n)*x**(r-2n)*B[i]**2n,0n);
  ck(direct===w**BigInt(k)+2n*(r-1n)*u**BigInt(k));tests++;
 }
}
console.log({tests,pairAdds});
```
