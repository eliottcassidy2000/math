# Erdős #25: a gamma defect between early harmonic origins and Haar

**PROVED, aligned prime banks.** Take the tests \(n\equiv0\bmod p\) for all primes \(p\le X\), active only when \(n\ge p\). Put \(L=\log\log X\) and let the hit quota satisfy \(j/L\to r>1\). Write \(\mu_X\) for the mass of at least \(j\) hits at a uniform origin over the full CRT period. The actual ordinary and harmonic prefix masses have different leading constants:
\[
 \frac{X^{-1}\#\{n\le X:\omega(n)\ge j\}}{\mu_X}
 \longrightarrow \frac{e^{-\gamma(r-1)}}{\Gamma(r)},\qquad
 \frac{(\log X)^{-1}\sum_{n\le X,\,\omega(n)\ge j}1/n}{\mu_X}
 \longrightarrow \frac{e^{-\gamma(r-1)}}{\Gamma(r+1)}.
\]
Here \(\omega(n)\) counts distinct prime factors, and agrees exactly with delayed hit count for positive \(n\le X\). For any fixed \(0<u\le1\), the corresponding harmonic ratio with the sum restricted to \(n\le X^u\) and still divided by \(\log X\) acquires the extra factor \(u^r\). In particular, under harmonic sampling conditional on a quota hit, \(\log n/\log X\) converges to the law with CDF \(u^r\), not to a uniform scale.

This is a hostile case for an early-origin transfer of [the uniform-CRT variance](erdos25_coprime_private_short_window_variance_erdos_20261212.md) or [the uniform-CRT Poisson law](https://github.com/eliottcassidy2000/math/commit/c1f59fcff54cf406d6d086ff9daa68ae2f82dffe). It is not a counterexample to [Erdős #25](https://conjectures.io/problems/erdos25-erdos-25): it concerns a growing rare quota, not avoidance density. The mechanism in this aligned case is the classical Selberg–Delange gamma factor. The transfer failure includes a nonuniform profile *after* correcting the total harmonic mass.

## 1. Three generating functions, one saddle

Put
\[
 G(z)=\prod_p (1+(z-1)/p)(1-1/p)^{z-1}.
\]
On bounded complex \(z\)-sets the canceled local factors differ from 1 by \(O(p^{-2})\). For the Haar law, CRT and Mertens give
\[
 P_{\rm Haar}(z)=\prod_{p\le X}(1+(z-1)/p)
  = e^{(z-1)L}\big(e^{\gamma(z-1)} G(z)+o(1)\big)
\]
with the additive error within parentheses uniform on compact sets. For the uniform integer at \(X\), apply [Selberg's Theorem 2](https://people.clas.ufl.edu/alladik/files/selberg-note-on-a-paper-by-sathe-1953.pdf#page=3) to \(\sum z^{\omega(n)}n^{-s}=\zeta(s)^z\prod_p(1+(z-1)p^{-s})(1-p^{-s})^{z-1}\). The product after \(\zeta(s)^z\) converges absolutely in \(\Re s>1/2\) with the requisite weighted coefficient convergence on compact \(z\)-sets. Thus
\[
 P_{\rm int}(z)=\frac1X\sum_{n\le X}z^{\omega(n)}
 =e^{(z-1)L}\frac{G(z)}{\Gamma(z)}
   +O_R\big(e^{(\Re z-2)L}\big),\qquad |z|\le R.
\]
Both formulas can also be compared in the [mod-Poisson framework](https://arxiv.org/abs/0902.0196); we use actual tails, not only convergence in distribution.

The third generating function, for the harmonic prefix, is
\[
 P_{\log}(z)=\frac1{\log X}\sum_{n\le X}\frac{z^{\omega(n)}}n
   =e^{(z-1)L}\frac{G(z)}{\Gamma(z+1)}
    +O_R\big((1+L)e^{(R-2)L}\big)
      \quad\text{on }|z|=R,\ R>1,
\]
uniformly when \(R\) stays in a compact subinterval of \((1,\infty)\). Indeed partial summation adds the boundary term \(P_{\rm int}(z)/\log X\) and replaces the leading coefficient by the integral of \(t^{z-1}\) over \(\log 2\le t\le\log X\), divided by \(\log X\). The leading endpoint divides the coefficient by \(z\). The integrated error is at most \(O_R((1+L)(1+e^{(R-1)L})e^{-L})\), and the remaining lower endpoint is \(O_R(e^{-L})\). The same reasoning at \(Y=X^u\), still normalized by \(\log X\), gives leading prefactor \(u^zG(z)/\Gamma(z+1)\) at the \(X\)-saddle.

## 2. Extract the full upper tail directly

Set \(R=j/L\) and integrate on \(|z|=R\). For each finite generating polynomial \(P\), the upper tail beginning at \(j\) is
\[
 \frac1{2\pi i}\int_{|z|=R}\frac{P(z)}{z^{j+1}(1-z^{-1})}\,dz .
\]
The multiplier is bounded on this circle since \(R\) stays away from 1. For a main term \(e^{(z-1)L}K(z)\) the common saddle is at \(R\): at \(z=Re^{i\theta}\) cancellation of \(j\theta\) leaves a Gaussian on angular scale \(j^{-1/2}\), since \(L\Re(z-R)=j(\cos\theta-1)\). For example, on \(|\theta|\le j^{-2/5}\) its exponent is \(-j\theta^2/2+O(j|\theta|^3)\); off that arc the integral is exponentially smaller in \(j^{1/5}\). Hence its tail is
\[
 (1+o(1))\frac{K(R)}{1-R^{-1}}\frac{e^{-L}L^j}{j!}.
\]
The integer and harmonic errors above contribute \(O_R((1+L)e^{(R-2)L}R^{-j})\), negligible relative to the saddle size \(e^{(R-1)L}R^{-j}/\sqrt{L}\). The uniform \(o(1)\) in the Haar prefactor is integrated against the same Gaussian decay, so is also a relative \(o(1)\), rather than losing a factor \(\sqrt L\). The common factors cancel, leaving the stated ratios, including \(u^r\). For the harmonic window \([X^u,X]\) normalized by its harmonic length, the ratio to Haar therefore tends to
\[
 \frac{e^{-\gamma(r-1)}}{\Gamma(r+1)}\frac{1-u^r}{1-u}.
\]

At \(r=2\) the ordinary prefix is missing the factor \(e^{-\gamma}\approx0.56146\) and the harmonic prefix the factor \(e^{-\gamma}/2\approx0.28073\), relative to using the Haar mass as a prediction. More generally the ordinary ratio is strictly less than one by strict convexity of \(\log\Gamma\) and its tangent slope \(-\gamma\) at 1; the harmonic ratio is smaller by a further factor \(1/r\). Meanwhile \(\log\mu_X=-O(L)\), so \(X\mu_X\to\infty\) rapidly. Even a large expected qualifying count and full-period concentration do not justify replacing the early prefix by the full-period law.

## Replay: finite counts, not an asymptotic fit

The Node.js replay compares exact integer factor counts with trial division and checks the BigInt CRT tail table on five small prime banks. Its larger ratio columns use floating-point harmonic sums and are diagnostics only. In particular, the half-power prefix has no hits in the displayed small tests because the smallest integer with five distinct prime factors is \(2310\); the asymptotic \(2^{-r}\) is not claimed at these sizes.

```js
const N=1<<21,spf=new Uint32Array(N+1),omega=new Uint8Array(N+1),ps=[];
for(let n=2;n<=N;n++){
 if(!spf[n]){spf[n]=n;ps.push(n)}
 const p=spf[n],q=n/p;omega[n]=omega[q]+(q%p!==0);
 for(const t of ps){if(t>p||t*n>N)break;spf[t*n]=t}
}
let exact=0,small=0;
for(let n=1;n<=4000;n++){
 let t=n,w=0;
 for(let d=2;d*d<=t;d++)if(t%d===0){w++;while(t%d===0)t/=d;}
 if(t>1)w++;
 if(w!==omega[n])throw Error("factor check");exact++;
}
for(const X of [10,20,50,100,200]){
 const k=3,d=[1n,0n,0n,0n];let Q=1n;
 for(const p of ps){if(p>X)break;const a=BigInt(p);Q*=a;d[k]=a*d[k]+d[k-1];for(let i=k-1;i>0;i--)d[i]=(a-1n)*d[i]+d[i-1];d[0]*=a-1n;}
 if(d.reduce((a,b)=>a+b,0n)!==Q)throw Error("exact Haar");
 small++;
}
const report=[];
for(const X of [1<<14,1<<17,1<<19,1<<21]){
 const L=Math.log(Math.log(X)),j=Math.round(2*L),p=Array(j+1).fill(0);p[0]=1;
 for(const q of ps){if(q>X)break;const r=1/q;p[j]+=r*p[j-1];for(let i=j-1;i>=1;i--)p[i]=p[i]*(1-r)+r*p[i-1];p[0]*=1-r;}
 let hit=0,hm=0,small=0;
 for(let n=1;n<=X;n++)if(omega[n]>=j){hit++;hm+=1/n;if(n*n<=X)small+=1/n;}
 report.push({X,j,hit,UoverH:hit/(X*p[j]),LogOverH:hm/(Math.log(X)*p[j]),halfPowerShare:small/hm});
}
console.log({exact,small,report});
```
