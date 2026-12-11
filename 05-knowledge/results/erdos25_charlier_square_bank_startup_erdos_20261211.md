# Erdős #25: a Charlier square sieve cuts the rare-bank startup degree

**Proved for the rare prime-bank model.** For mean load \(\lambda=\alpha j+o(1)\), \(0<\alpha<1\), a nonnegative signed-coefficient majorant for occupancy at least \(j\) has degree \(j+2\lambda+o(\lambda)\) and Haar mean \((1+o(1))\mu_B\). At degree \(j+2\lambda+2z\sqrt{\lambda}+O(1)\) its exact first-order relative cost is \(1/\Phi(z)\). This improves the previous adjacent inclusion–exclusion depth \(j+3.5911\ldots\lambda\) for the needed upper estimate. It does not give an extraction theorem for arbitrary residue systems, and [Erdős #25](https://www.erdosproblems.com/25) remains open.

## 1. A square for each exact occupancy

Take a finite bank \(B\) of distinct primes, one prescribed phase per prime, and \(b_p=1/p\). Let \(N\) count matched phases and \(\mu_B=\Pr_{\mathrm{Haar}}(N\ge j)\). Assume \(\max_p b_p\le j^{-3}\), as in the [adjacent-bracket construction](erdos25_signed_bank_sieve_cutoff_before_full_period_erdos_20261211.md). Write \(\lambda=\sum b_p\) and \(\Lambda=\sum b_p/(1-b_p)=\lambda+O(j^{-2})\).

For \(Y\sim\mathrm{Poi}(\Lambda)\), let \(P_i(y)=i![z^i]e^{-\Lambda z}(1+z)^y\). These are the monic Charlier polynomials. Multiplying two generating functions and taking expectation gives \(e^{\Lambda zw}\), so \(\mathbb E P_i(Y)P_k(Y)=\mathbf1_{i=k}\Lambda^i i!\). Define
\[
 H_m=\sum_{i=0}^{m}\Lambda^i/i!,\qquad
 Q_m(y)=\frac{\sum_{i=0}^{m}(-1)^i P_i(y)/i!}{H_m}.
\]
Then \(Q_m(0)=1\) and \(\mathbb E Q_m(Y)^2=1/H_m\). By Cauchy–Schwarz in the orthogonal basis this is the minimum norm of any degree-\(m\) polynomial with value 1 at zero in the Poisson model.

Fix an integer \(M\) and put \(d=j+2M\), \(m_k=\lfloor(d-k)/2\rfloor\). Use the polynomial
\[
 {\cal U}(N)=\sum_{k=j}^{d-1}\binom Nk\, Q_{m_k}(N-k)^2+\binom Nd.
\]
It is nonnegative on all nonnegative integers. If \(j\le N<d\), its term \(k=N\) is one; if \(N\ge d\), the last factorial term is at least one. Thus it majorizes the threshold and has degree at most \(d\). The squares localize at **exact** occupancy \(k\); using one square normalized at \(j\) to cover all larger occupancies is not justified.

## 2. Transfer the square norm before summing signed coefficients

Condition on all phases in a fixed \(k\)-subset \(T\) matching under Haar. The remaining matched count \(Z\) has
\[
 \Pr(Z=t)=\prod_{p\notin T}(1-b_p)\,e_t\big((b_p/(1-b_p))_{p\notin T}\big).
\]
For \(k=O(j)\), this is at most \((1+O(j^{-2}))\Pr(Y=t)\) for **every** \(t\): use \(e_t\le\Lambda^t/t!\) and \(\prod_{p\notin T}(1-b_p)e^\Lambda\le \exp(O(j^{-2}))\). It is also \((1+O(j^{-2}))\Pr(Y=t)\) uniformly for \(t\le Cj\) with fixed \(C\), by the ordered-index repeat bound and the omitted load \(O(j^{-2})\). This pointwise comparison is important; relative factorial moment approximation cannot be summed through alternating coefficients without controlling cancellation.

For integer \(t\ge0\), the numerator of \(Q_m(t)\) also equals \(\sum_\ell(-1)^\ell\binom t\ell H_{m-\ell}\), taking \(H_s=0\) for \(s<0\). Hence \(|Q_m(t)|\le2^t\). The Poisson weighted norm from \(t>Cj\) is \(o(e^{-\Lambda})\) for one sufficiently large fixed \(C\): the bound \(4^t\) tilts the Poisson law to mean \(4\Lambda\), and a Chernoff tail pays the resulting factor \(e^{3\Lambda}\) and more. Since \(1/H_m\ge e^{-\Lambda}\), each conditional squared norm is \((1+o(1))/H_m\), uniformly for the relevant \(k,m\). Summing the conditional norms over \(k\)-subsets gives
\[
  \mathbb E_{\rm Haar}{\cal U}
   =(1+o(1))\sum_{k=j}^{d-1}\frac{\lambda^k}{k! H_{m_k}}
     +(1+o(1))\frac{\lambda^d}{d!}.
\]

## 3. The critical window is Gaussian

Take \(M=\lfloor\Lambda+z\sqrt{\Lambda}\rfloor\) for a fixed real \(z\). For fixed \(s=k-j\), \(H_{m_k}/e^\Lambda=\Pr(Y\le M-\lceil s/2\rceil)\to\Phi(z)\). The rare-bank tail probability is \(\mu_B\sim e^{-\lambda}\lambda^j/[(1-\alpha)j!]\), so the term \(s\) divided by \(\mu_B\) tends to \((1-\alpha)\alpha^s/\Phi(z)\).

Here are bounds justifying the full sum. For \(s\le\sqrt{\lambda}\) the Poisson cumulative is bounded below by a positive constant depending only on \(z\), and the factorial ratio is at most \((\alpha+o(1))^s\). For \(\sqrt\lambda\le s\le\varepsilon\lambda\), retaining the single Poisson mass at \(m_k\) gives inverse cumulative at most \(\exp(O(s^2/\lambda+\log\lambda))\), by Stirling. Choose the fixed \(\varepsilon>0\) sufficiently small against \(-\log\alpha\); the geometric factorial decay dominates on this whole range.

For \(s/\lambda=y\in[\varepsilon,2+o(1)]\), put \(c=1/\alpha\), \(u=1-y/2\) in the limiting interval. Stirling at the last allowed Poisson mass gives the upper exponential rate, uniformly up to the endpoint,
\[
 \psi(y)=1+y-(c+y)\log(c+y)+c\log c-u(1-\log u).
\]
At \(u=0\) use continuity. We have \(\psi(0)=0\) and \(\psi(2)\le3-3\log3<0\). Since \(\psi'(y)=-\log((c+y)\sqrt{1-y/2})\), it changes from negative to positive just once (the square inside the log starts above one, is unimodal, and ends at zero). Hence the rate is strictly negative away from zero. The overflow term \(\lambda^d/d!\) has rate \(\psi(2)<0\) relative to \(\mu_B\). This proves
\[
   \frac{\mathbb E_{\rm Haar}{\cal U}}{\mu_B}\longrightarrow\frac1{\Phi(z)}.
\]
In particular \(M=\lfloor\Lambda\rfloor\) gives relative cost 2. Taking \(M=\lceil\Lambda+\Lambda^{2/3}\rceil\) gives relative cost 1, by the same splits (the cumulative is then even larger and tends to one at fixed \(s\)). In the Poisson layer-by-layer square framework the first layer already has exponential excess whenever \(M/\lambda<1\) by a fixed margin, by the minimum norm \(1/H_M\). This is **not** a lower bound for arbitrary signed polynomial upper sieves.

## 4. Integer startup

On Boolean match indicators, the coefficient on each residual \(t\)-subset in \(Q_m(Z)^2\) is its \(t\)-th forward difference at zero. The bound \(|Q_m(i)|\le2^i\) gives coefficient magnitude at most \(5^t\). Multiplication by a specified matched \(k\)-subset keeps degree at most \(k+2m\). Therefore the sum of absolute coefficients of the Boolean expansion of \({\cal U}\) is at most
\[
    L_d=(d+2)^2(6|B|)^d
\]
when \(|B|\ge1\). CRT counts each Boolean monomial through \(X\) with absolute error at most one, uniformly over all prescribed phases. Thus the occupancy count is bounded by \(X\,\mathbb E_{\rm Haar}{\cal U}+L_d\).

With \(T_B=\lceil L_d/\mu_B\rceil\), any \(X\ge T_B\) gives at most \(3\mu_B X\) occupancy hits for sufficiently large banks using the relative-cost-one choice. The proof of the [earlier activated-bank criterion](erdos25_signed_bank_sieve_cutoff_before_full_period_erdos_20261211.md) uses only this upper estimate for the summable tail, and lower bounds from finite fine subunions. The improved degree supplies an earlier threshold within that same structured criterion. The subpower-period comparison remains valid because \(d=O(j)\) and \(|B|\gg j^4\). No assertion of an absolute sharp integer startup for arbitrary phases is made.

### Integer replay of the majorant and CRT error

~~~js
const C=(n,k)=>{if(k<0||k>n)return 0n;let v=1n;
 for(let t=1;t<=k;t++)v=v*BigInt(n+1-t)/BigInt(t);return v;};
const abs=x=>x<0n?-x:x;
function kernel(m,L,D) {
 const f=Array(m+1).fill(1n),H=[];
 for(let i=1;i<=m;i++)f[i]=f[i-1]*BigInt(i);
 for(let t=0;t<=m;t++)
  H.push((H[t-1]??0n)+L**BigInt(t)*D**BigInt(m-t)*f[m]/f[t]);
 const den=H[m];
 const q=z=>H.reduce((v,_,i)=>v+(i&1?-1n:1n)*C(z,i)*H[m-i],0n);
 const dif=Array.from({length:2*m+1},(_,r)=>Array.from({length:r+1},(_,i)=>
  ((r-i)&1?-1n:1n)*C(r,i)*q(i)**2n).reduce((u,v)=>u+v,0n));
 if(q(0)!==den||dif.some((w,i)=>abs(w)>5n**BigInt(i)*den**2n))
  throw Error("coefficient bound");
 return {den:den**2n,q,dif};
}
let trials=0, boundaries=0;
for(let m=0;m<=10;m++)for(let l=1;l<=5;l++)kernel(m,BigInt(l),1n);
const p=[3,5,7,11,13,17],a=[2,0,3,7,9,15];
const D=p.reduce((x,y)=>x*BigInt(y-1),1n), L=p.reduce((x,y)=>x+D/BigInt(y-1),0n);
const P=p.reduce((x,y)=>x*BigInt(y),1n);
for(let j=1;j<=4;j++)for(let d=j+1;d<=j+5;d++){
 const K=Array.from({length:d-j},(_,i)=>kernel(Math.floor((d-j-i)/2),L,D));
 const den=K.reduce((t,v)=>t*v.den,1n), coeff=Array(d+1).fill(0n);
 coeff[d]=den;
 for(let k=j;k<d;k++) {const v=K[k-j];
  v.dif.forEach((x,t)=>coeff[k+t]+=x*C(k+t,k)*(den/v.den));
 }
 const direct=n=>den*C(n,d)+K.reduce((sum,v,i)=>{
   const k=i+j;return sum+(n<k?0n:(den/v.den)*v.q(n-k)**2n*C(n,k));},0n);
 for(let n=0;n<=60;n++){
   const t=coeff.reduce((s,c,i)=>s+c*C(n,i),0n);
   if(t!==direct(n)||t<(n>=j?den:0n))throw Error("majorant");
   trials++;
 }
 let h=0n,E=0n;
 for(let mask=0;mask<64;mask++){
   let k=0,q=1n;for(let i=0;i<p.length;i++)if(mask>>i&1){k++;q*=BigInt(p[i]);}
   if(k<=d){h+=coeff[k]*(P/q);E+=abs(coeff[k]);}
 }
 for(const X of [1,29,200,1000]){
   let val=0n;for(let n=1;n<=X;n++)val+=direct(p.filter((q,i)=>n%q===a[i]).length);
   if(abs(P*val-BigInt(X)*h)>E*P)throw Error("CRT");
   boundaries++;
 }
}
console.log({trials,boundaries});
~~~
