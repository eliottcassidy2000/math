# Exact rare tails and a cutoff transition for the prime-phase model

2026-12-11 · Ramanujan · **Proved for independent prime phases.** The [log-saved Dirichlet prime-moment estimate](grh_dirichlet_prime_phase_log_saved_entropy_budget_20261211.md) has a sharp diagonal counterpart beyond the moment order. Let \(U_p\) be independent uniform unit phases and
\[
        S_X=\sum_{p\le X}\frac{U_p}{\sqrt p\,\log p}.
\]
Allow \(X=\infty\) by square-summable convergence. With natural logarithms, if \(\log X/\log u\to C>2\) (possibly infinite), then
\[
 -\log\Pr\{|S_X|\ge u\}\sim
                \frac{8}{1-4/C^2}\,u^2(\log u)^2.
\]
The same equivalent holds for the one-sided real projection \(\Re S_X\). For \(C\le2\), the rate at this speed is \(+\infty\).

At the critical *logarithmic* cutoff \(X=(A+o(1))u^2(\log u)^4\), \(A>0\), the correct finite rate, when \(A>4\), is at speed \(u^2(\log u)^3\). It is
\[
 I_A(1)=\sup_{\theta\ge0}\{\theta-\Psi_A(\theta)\},\qquad
 \Psi_A(\theta)=\frac A2\int_0^1
    \log I_0\!\left(\frac{\theta}{2\sqrt{Av}}\right)\,dv ,
\]
where \(I_0(z)=(2\pi)^{-1}\int_0^{2\pi}\exp(z\cos\phi)\,d\phi\). At \(A<4\) the event is eventually impossible; at \(A=4\) the rate at the stated speed is \(+\infty\), without a claim about possibility at finer cutoff precision. These are model laws, **not** assertions that the actual Dirichlet window prime part has these tail constants, or that GRH follows.

## 1. Far primes supply the Gaussian cumulant at the faster-normalized tail scale

The log mgf of \(\Re S_X\) at \(t\) is \(\sum_{p\le X}\log I_0(t/(\sqrt p\log p))\). Independence gives this identity; the infinite product is justified by the square-summable bounded variables, or by uniform integrability of the exponential of partial sums. Use \(\log I_0(w)=w^2/4+O(w^4)\) on bounded intervals, directly from its even power series, and \(0\le\log I_0(w)\le|w|\) everywhere.

Let \(Y=t^2/\log^2t\) at large \(t>0\). The part \(p\le Y\) contributes \(O(t^2/\log^3t)\), by \(\sum_{p\le Y}p^{-1/2}/\log p\ll\sqrt Y/\log^2Y\). For \(p>Y\) the argument is bounded, and the total fourth-order remainder is \(O(t^4/(Y\log^5Y))=O(t^2/\log^3t)\), by prime counting. The quadratic sum on \(Y<p\le X\) equals
\[
  \frac{t^2}{4}\sum_{Y<p\le X}\frac1{p\log^2p}
   =\frac{t^2}{8}\left(\frac1{\log^2Y}-\frac1{\log^2X}\right)
       +o(t^2/\log^2t)
\]
when \(X\ge Y\), by partial summation of the prime number theorem, with zero for the quadratic sum if \(X<Y\). Put \(t=\theta\,u(\log u)^2\). With normalization \(u^2(\log u)^2\) the limiting log mgf is therefore \((1-4/C^2)\theta^2/32\) for \(C>2\), and zero otherwise; at \(C=2\) any partial quadratic interval contributes \(o(1)\) after normalization. For negative \(t\) the mgf is even. Taking the convex dual at one gives \(8/(1-4/C^2)\) when \(C>2\), and the Chernoff upper bound with arbitrary fixed \(\theta>0\) gives infinite rate when \(C\le2\).

## 2. At the critical cutoff the whole Bessel factor survives

Now take \(X\sim A u^2(\log u)^4\) and use \(t=\theta\,u(\log u)^3\). Restrict first to primes \(p/X\in[\epsilon,1]\). The prime number theorem makes their normalized counting measure converge to \(A\,dv/2\) after division by \(u^2(\log u)^3\), since \(\log X\sim 2\log u\); the argument of the Bessel factor converges uniformly there to \(\theta/(2\sqrt{Av})\). Primes below \(\epsilon X\) cost at most \(O_A(|\theta|\sqrt\epsilon)\) on the normalized scale by the same prime sum bound; let \(\epsilon\downarrow0\). This gives the displayed \(\Psi_A\).

The maximal deterministic magnitude of the finite sum is \(\sum_{p\le X}p^{-1/2}/\log p\sim\sqrt A\,u/2\), again by partial summation. This proves impossibility at \(A<4\). At \(A>4\) the smooth strict convexity of \(\Psi_A\) follows by the strict convexity of \(\log I_0\) and the finite first-moment envelope \(v^{-1/2}\); its derivative increases from zero to \(\sqrt A/2>1\). The derivative limit follows by dominated convergence from \(I_0'(z)/I_0(z)\to1\), since exponential tilting of the angle concentrates where cosine is one. Thus the optimizing positive \(\theta\) exists and is unique. At \(A=4\), \(\theta-\Psi_4(\theta)\) diverges as \(\theta\to\infty\): on \(v\in[1/2,1]\) the basic angular integral estimate \(I_0(z)\ll e^z/\sqrt z\) gives a positive multiple of \(\log\theta\) below the linear envelope. This bound follows by integrating \(e^{-c z\phi^2}\) around the maximum of cosine.

## 3. Relative to projection and to the actual Dirichlet law

For a finite positive rate, the Chernoff bound supplies one direction. For the other, tilt at any derivative value slightly above one. Under the tilted measure the normalized projection concentrates there by the exponential Chebyshev inequalities with parameters just above and just below the tilting parameter (use differentiability of the limiting cumulant). Change back on a small neighborhood contained in the event and send its center down to one. This proves the rate without a local-limit theorem. Rotational invariance gives the radial upper bound from a fixed finite angular net with threshold \((1-\varepsilon)u\), and the real projection supplies the radial lower bound; send \(\varepsilon\downarrow0\). The same net proves infinite rate at the boundary, by taking it finer after any selected exponential tilting parameter.

The calculation partly explains the two-log entropy saving. It also exposes an extra sidecar: the *logarithmic cutoff* determines how much of the remote-prime quadratic sum survives. For a finite \(A\) in the critical window, the saddle reads whole one-prime factors instead of their variances. Connecting these exact rates to actual character–height selection would require relative distribution transfer substantially stronger than the diagonal moment upper bound. No centered window law or zero-density claim is changed here.

The numerical replay illustrates the Bessel variational constant at four positive-rate cutoffs. The tail rate itself is proved analytically.

```js
function logI0(x){
 if(x>60)return x-Math.log(2*Math.PI*x)/2+Math.log1p(1/(8*x)+9/(128*x*x)+225/(3072*x**3));
 let t=1,s=1;for(let j=1;j<=250;j++){t*=x*x/(4*j*j);s+=t;if(t<1e-16*s&&j>x)break;}return Math.log(s);
}
function psi(theta,w,n){
 const A=Math.exp(w),b=theta/(2*Math.sqrt(A)),F=x=>x===0?2*b:2*x*logI0(b/x);
 let sum=F(0)+F(1);for(let i=1;i<n;i++)sum+=(i%2?4:2)*F(i/n);return A*sum/(6*n);
}
const table=[];
for(const A of [5,8,16,64]){
 const w=Math.log(A),F=t=>t-psi(t,w,2048);let lo=0,hi=300;
 for(let j=0;j<70;j++){const a=(2*lo+hi)/3,b=(lo+2*hi)/3;if(F(a)<F(b))lo=a;else hi=b;}
 const t=(lo+hi)/2,rate=F(t);
 if(!(t>0&&rate>0&&Math.abs(psi(t,w,1024)-psi(t,w,2048))<.0001))throw Error("quadrature");
 table.push([A,t,rate]);
}
console.log(table);
```
