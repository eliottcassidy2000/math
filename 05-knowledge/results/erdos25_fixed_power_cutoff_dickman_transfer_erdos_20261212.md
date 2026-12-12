# Erdős #25: the early-origin correction at a fixed power cutoff is Dickman

**PROVED for aligned prime banks.** Fix \(0<\theta\le1\). Use the delayed zero-phase tests at primes \(p\le X^\theta\), and quota \(j/\log\log X\to r>1\). Let \(\mu_{X,\theta}\) be the full-CRT mass of at least \(j\) hits. Let \(D_{r-1}\) be the sum of the points of a Poisson process on \((0,1]\) of intensity \((r-1)\,dt/t\) (a generalized Dickman variable). For each fixed \(0<u\le1\),
\[
 \frac{X^{-u}\#\{n\le X^u:\omega_{X^\theta}(n)\ge j\}}{\mu_{X,\theta}}
 \ \longrightarrow\ \Pr(\theta D_{r-1}\le u),
 \qquad
 \frac{(\log X)^{-1}\sum_{n\le X^u,\;\omega_{X^\theta}(n)\ge j}1/n}{\mu_{X,\theta}}
 \ \longrightarrow\ \mathbb E (u-\theta D_{r-1})_+ .
\]
Here \(\omega_y(n)\) counts distinct prime divisors at most \(y\); every such hit satisfies activation \(p\le n\). Under harmonic sampling conditional on a hit in \([1,X]\), the limiting CDF of \(\log n/\log X\) is \(\mathbb E(u-\theta D_{r-1})_+/\mathbb E(1-\theta D_{r-1})_+\).

At \(\theta=1\) this recovers the [gamma defect for the full prime bank](erdos25_aligned_prime_harmonic_gamma_defect_erdos_20261212.md). Every positive fixed \(\theta\) still loses mass. In the sequential limit \(X\to\infty\) followed by \(\theta\downarrow0\), the harmonic correction is
\[
 u-(r-1)\theta+O_{r,u}\big(\theta e^{-(u/\theta)\log(u/\theta)+O_r(u/\theta)}\big),
\]
whereas the ordinary ratio approaches one with no linear loss. For example \(r=2,\theta=1/2,u=1\) gives ordinary ratio approximately \(0.90603\) and harmonic ratio \(0.52320\). This is an exact correction for a specific analytic model; it does not give uniformity when \(\theta\) depends on \(X\), nor resolve [Erdős #25](https://conjectures.io/problems/erdos25-erdos-25).

## 1. Remove the large primes by a finite signed convolution

Write \(\lambda=\log\log X\) and \(G(z)=\prod_p(1+(z-1)/p)(1-1/p)^{z-1}\). Set \(P_y^+(n)=\{p>y:p\mid n\}\), where \(y=X^\theta\). For \(z\ne0\),
\[
 z^{\omega_y(n)}
 =\sum_{S\subseteq P_y^+(n)}(1-z)^{|S|}z^{\omega(n)-|S|}.
\]
In a term with product \(d=\prod_{p\in S}p\) and \(n=dm\), the last exponent is \(\omega(m)\) unless a selected prime divides \(m\) as well. There are at most \(\lfloor u/\theta\rfloor\) selected primes. Uniformly on any fixed circle with radius \(R>1\), the total error from the repeated-prime terms is \(O(X^{-\theta/2})\) for either normalized average used above. Indeed \(R^{\omega(n)}\ll_{R,\epsilon}X^\epsilon\) for \(n\le X\); after bounding the number or harmonic weight of multiples, a repeated selected prime costs \(\sum_{p>y}p^{-2}\ll X^{-\theta}\), while the reciprocal mass of all other selected large primes is bounded in terms of \(\theta\). Take \(\epsilon=\theta/2\).

Let
\[
 W_z(v)=\sum_{k\ge0}\frac{(1-z)^k}{k!}
 \int_{\substack{t_1,\ldots,t_k\ge1\\t_1+\cdots+t_k\le v}}
 (v-t_1-\cdots-t_k)^z\prod_{i=1}^k\frac{dt_i}{t_i}\qquad(v\ge0).
\]
The empty term is \(v^z\) and the sum is locally finite. For \(\Re z>1\), the leading prefactors after factoring out \(e^{(z-1)\lambda}\) from the harmonic and ordinary generating functions are respectively
\[
 \frac{G(z)}{\Gamma(z+1)}\,\theta^z W_z(u/\theta),
 \qquad
 \frac{G(z)}{\Gamma(z+1)}\,\theta^{z-1} W'_z(u/\theta).
\]
To obtain them, use [Selberg–Delange](https://people.clas.ufl.edu/alladik/files/selberg-note-on-a-paper-by-sathe-1953.pdf#page=3) for the inner \(m\)-sum and its partial summation for the harmonic version. For the ordinary average each selected prime has weight \(1/p\), since the inner length is \(X^u/d\); for the harmonic average this is the explicit weight from \(1/(dm)\). Write \(t_i=\log p_i/(\theta\log X)\). Mertens turns those reciprocal-prime sums into \(dt_i/t_i\), and distinctness of the selected primes explains the \(1/k!\). Near a point with \(u-\theta\sum t_i\le\eta\), the normalized inner main term is bounded by \(O(\eta^{\Re z})\) in the harmonic case and \(O(\eta^{\Re z-1})\) in the ordinary case. The set of large-prime tuples has bounded total reciprocal weight; hence one can first expand away from the small inner-length boundary and then let \(\eta\downarrow0\). Both asymptotics are uniform relative to the exponential scale \(e^{(\Re z-1)\lambda}\) on compact neighborhoods of the positive saddle \(r\).

For clarity, minor arcs in the rare-tail extraction are also harmless. On the fixed-radius circles near \(r\), each inner ordinary average is \(O_R((\log(2Y))^{\Re z-1})\) for \(Y\ge1\); the unnormalized inner harmonic sum is \(O_R(1+(\log(2Y))^{\Re z})\) by partial summation, since the circle stays away from zero. After the reciprocal-prime convolution, these give at most \(O_{\theta,R}(e^{\max(\Re z-1,0)\lambda})\) for the ordinary average and \(O_{\theta,R}(e^{(\max(\Re z,0)-1)\lambda})\) for the harmonic average. On any closed arc outside a fixed neighborhood of the positive saddle, both are exponentially smaller than the positive saddle scale for \(r>1\).

The full-CRT prefactor is \(\theta^{z-1}e^{\gamma(z-1)}G(z)\). Apply the [same upper-tail Laurent multiplier](erdos25_aligned_prime_harmonic_gamma_defect_erdos_20261212.md) \(1/(1-z^{-1})\) and saddle \(z=j/\lambda\) to all three functions. The two actual-to-Haar ratios tend to \(\theta W_r(u/\theta)/C_r\) and \(W'_r(u/\theta)/C_r\), respectively, with \(C_r=\Gamma(r+1)e^{\gamma(r-1)}\).

## 2. Identify the entire correction by Laplace transform

For real \(s>0\), the defining finite convolutions give
\[
 \mathcal L W_r(s)=\Gamma(r+1)s^{-r-1}
             \exp\!\left((1-r)\int_1^\infty e^{-st}\frac{dt}{t}\right).
\]
The transform can sum them absolutely, replacing \(1-r\) by its absolute value if needed. Since
\[
 \int_1^\infty e^{-st}\frac{dt}{t}
  =-\gamma-\log s +\int_0^1 (1-e^{-st})\frac{dt}{t},
\]
we get \(s^2\mathcal L W_r(s)/C_r=\mathbb E e^{-sD_{r-1}}\). This is the standard [scale-invariant Poisson process](https://www.columbia.edu/cu/simontavare/STpapers-pdf/ABT99a.pdf#page=2); its sum is finite almost surely since its mean is \(r-1\). The Laplace transform of \(v\mapsto(v-D)_+\) is \(e^{-sD}/s^2\). Thus \(W_r(v)/C_r=\mathbb E(v-D_{r-1})_+\), and differentiation gives the CDF. There are no atoms: jumps in \((\epsilon,1]\) have continuous sizes whenever any occur, and the atom from no such jump has mass \(\epsilon^{r-1}\); sending \(\epsilon\) down to zero eliminates atoms even after adding the independent smaller jumps. The CDF and the positive-part expectation are positive at every positive argument, by requiring no jumps above a sufficiently small cutoff and applying Markov to the remaining small sum.

This yields both limits and a positive form for the signed convolutions. For \(v\le1\) the convolution sum is just \(v^r\), recovering the gamma factors directly. For large \(v\), the moment generating function satisfies
\[
 \log \mathbb E e^{sD_{r-1}}
   =(r-1)\int_0^1(e^{st}-1)\frac{dt}{t}
   \le (r-1)(e^s-1).
\]
Using \(s=\log v\) bounds the upper tail by \(\exp(-v\log v+O_r(v))\), and the integrated tail by the same bound up to division by \(\log v\). Finally \(\mathbb E(u-\theta D)_+=u-\theta(r-1)+\theta\mathbb E(D-u/\theta)_+\). This gives the claimed sequential recovery and explains why the harmonic first-order loss survives when the ordinary loss is already very small.

## 3. Positive divisor measure for the real tilt

There is a direct finite formula at real \(r>1\). Expand \(r^{\omega_y(n)}\) as a sum of \((r-1)^{\omega(d)}\) over squarefree \(d\mid n\) with primes at most \(y\). After dividing by the full-CRT generating function at \(r\), the divisor \(d\) has independent prime selections with probabilities \((r-1)/(p+r-1)\). Write \(A=\log d/\log X\). For the harmonic prefix the exact normalized generating function is
\[
 \mathbb E \frac{H_{\lfloor X^u/d\rfloor}}{\log X}
       =\mathbb E (u-A)_+ + O(1/\log X),\qquad H_0=0 .
\]
For the ordinary prefix it is \(\mathbb E[d\lfloor X^u/d\rfloor/X^u]\). In the fixed-power regime \(A\Rightarrow\theta D_{r-1}\): the product of Laplace factors converges using \(\sum_{p\le y} p^{-1}(1-e^{-s\log p/\log y})\to\int_0^1(1-e^{-st})dt/t\), first away from zero and then bounding the small primes by \((s/\log y)\sum_{p\le y^\epsilon}\log p/p=O(s\epsilon)\). This explains the Dickman loss as divisors spending some of the available log prefix. The arithmetic floor is necessary in the finite ordinary formula; it tends to the indicator after splitting at \(A=u\pm\eta\) and using the atomless limit. For \(\theta=\theta(X)\to0\), these same finite formulas already give recovery of the *real generating values* at fixed \(r,u\): \(\mathbb E A\ll_r \theta+1/\log X\). They do not by themselves give uniform rare-tail recovery, which needs complex-frequency control beyond a real tilt.

## Exact algebra replay

Node.js, no dependencies. Checks 180,000 integer inclusion-exclusion identities, including 8,913 terms where a selected large prime still divides the residual factor. The final two decimals are evaluations of the elementary \(k\le1\), \(r=2,\theta=1/2,u=1\) limit formulas, not a finite-size fit.

```js
function pf(n){
 const a=[];for(let p=2;p*p<=n;p++)if(n%p===0){a.push(p);while(n%p===0)n/=p;}
 if(n>1)a.push(n);return a;
}
const X=15000, P=Array.from({length:X+1},(_,n)=>pf(n));
let checks=0,repeated=0;
for(let n=1;n<=X;n++)for(const y of [3,Math.floor(X**0.25),Math.floor(X**0.5),Math.floor(X**0.75)]){
 const q=P[n].filter(p=>p>y);
 for(const r of [2n,3n,4n]){
   const want=r**BigInt(P[n].length-q.length);let found=0n;
   for(let m=0;m<1<<q.length;m++){
     let d=1,k=0,f=0;for(let i=0;i<q.length;i++)if(m>>i&1){d*=q[i];k++;}
     for(let i=0;i<q.length;i++)if((m>>i&1)&&n/d%q[i]===0)f++;
     if(f)repeated++;
     found+=(1n-r)**BigInt(k)*r**BigInt(P[n/d].length-f);
   }
   if(want!==found)throw Error([n,y,String(r),String(found),String(want)]);
   checks++;
 }
}
const g=.5772156649015329;
const theta=.5;
const c=2*Math.exp(g),F=2.5+Math.log(theta)-2*theta+theta*theta/2;
const d=4+2*Math.log(theta)-2*theta;
console.log({checks,repeated,halfPowerHarmonic:F/(theta*c),halfPowerOrdinary:d/(theta*c)});
```
