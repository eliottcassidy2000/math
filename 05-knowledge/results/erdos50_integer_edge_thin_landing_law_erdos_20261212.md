# Erdős #50: thin landing windows immediately above integer tail thresholds

**PROVED for the independent prime tail, not for the full derivative problem.** Let \(T_y=\sum_{p>y}B_p\log(p/(p-1))\), with the \(B_p\) independent and \(\Pr(B_p=1)=1/p\). Write \(\lambda=\log y\). Fix an integer \(k\ge1\), real \(0\le a<b\), and \(\beta>0\); put \(\delta=\lambda^{-\beta}\). Then
\[
 \Pr(k+a\delta<yT_y\le k+b\delta)\sim
 \begin{cases}
 (b-a)\,\beta\,\lambda^{-2-\beta}\log\lambda,& k=1,\\[2mm]
 (b-a)\,J_k\,\lambda^{-k-1-\beta},& k\ge2,
 \end{cases}
\]
where \(J_k\) is the right-hand density at \(k\) of the \((k+1)\)-fold convolution of \(1_{(0,1)}(t)\,dt/t\), divided by \((k+1)!\). In particular \(J_2=\pi^2/24\), and, writing \(m=k+1\),
\[
       J_k=\frac{e}{m!(m-1)!}
           \left(1+\frac1m+\frac{3}{2m^2}+O(m^{-3})\right)
           \qquad(k\to\infty).
\]
The limit in \(y\) is for fixed \(k\); the displayed large-\(k\) estimate concerns the resulting constants.

This complements the [fixed-integer exceedance crossover](https://github.com/eliottcassidy2000/math/commit/15beb80), the [continuum cusp](https://github.com/eliottcassidy2000/math/commit/44e9273860db6fd9a3372a45cb27e171c4306760), and the [local crossover across the threshold for \(k\ge2\)](https://github.com/eliottcassidy2000/math/commit/7b17c6bf7901333bfb2a00bdba25de843fe98b79). Here the windows start on or above the threshold, where the \(k\)-jump sector does not contribute at leading order. The first integer has a logarithmic enhancement, not a finite slice coefficient. [Kaczynski's concurrent first-integer local law](https://github.com/eliottcassidy2000/math/commit/f8e639038bc00c84d84d4349445368534b70d667) independently proves that case and also gives the conditional size of the smaller jump. The argument below treats every fixed integer and arbitrary inverse-polylogarithmic widths with one local tuple bound.

## 1. Exact marked count at the accuracy of a thin interval

Write \(x_p=y\log(p/(p-1))\), so the maximum jump is \(1+O(1/y)\). Keep the primes with \(x_p\ge\epsilon=\lambda^{-B}\), where \(B\) is a sufficiently large fixed constant. The mean total of omitted scaled jumps is \(O(\epsilon/\lambda)\), by summing \(y/p^2\) over \(p\gg y/\epsilon\). Choose a buffer \(\eta=\lambda^{-D}\) with \(D>\max(\beta+1,(1+\beta)/k)\), and then choose \(B>D+k+\beta+2\). The probability that the omitted sum exceeds \(\eta\) is \(o(\lambda^{-k-1}\delta)\). This sandwiches the local event between visible-event windows with endpoints shifted by at most \(\eta\). The expected number \(\Lambda\) of visible marks is \(O(\log\lambda/\lambda)\).

Fewer than \(k\) visible marks cannot reach the padded window. With exactly \(k\), each mark would have to lie within \(O_k(\eta+y^{-1})\) of 1, since the lower endpoint is at least \(k-\eta\); their probability is \(O_k((\eta/\lambda)^k)\), negligible by the choice of \(D\). At the other end, choose a fixed integer \(M>k+1+\beta\). The probability of more than \(M\) marks is \(O_M(\Lambda^{M+1})\), negligible. For a count \(l\in[k+2,M]\) at least one mark must have size at least \(k/(2M)\). Fix the other \(l-1\) marks and sum over this distinguished one: its reciprocal-prime weight in the resulting interval is \(O_{k,M}(\delta/\lambda)\) by the effective prime number theorem. The other marks cost at most \(\Lambda^{l-1}\); each such \(l\) is negligible even with the power loss \((\log\lambda)^{l-1}\). This localizes the \(k+2\)-mark error, rather than estimating it by the probability of ever seeing \(k+2\) marks.

What remains is exactly \(m=k+1\) visible marks. The probability of excluding the other visible marks is \(1+O(\Lambda)\), uniformly over the choices. For these ordered marked tuples, repeated primes can be dropped at an exponentially small cost in \(\lambda\) (one repeated factor costs \(\sum_{p>y}p^{-2}\)). The [effective PNT](https://arxiv.org/abs/2204.01980) and partial summation approximate \(\lambda\sum_{p>y,\,x_p\ge\epsilon}p^{-1}\delta_{x_p}\) on every interval by the density \(\lambda/(\lambda-\log x)\,dx/x\) truncated to \([\epsilon,1]\), with uniform absolute discrepancy \(O_B(\lambda^{O_B(1)}e^{-c\sqrt{\lambda}})\). In this calculation \(p=y/x+1/2+O(x/y)\) and the short part above 1 contributes to the same error. Iterating this interval discrepancy one coordinate at a time works for a sum slab: after fixing the other coordinates its section is an interval. The other coordinate masses are \(O_B(\log\lambda)\), so the accumulated error is still negligible compared with \(\delta\). The continuous density factor \(\lambda/(\lambda-\log x)\) is \(1+O_B(\log\lambda/\lambda)\) throughout the truncated range. Thus the local event is \(\lambda^{-m}/m!\) times the stated continuous slab mass, up to relative errors tending to zero. The padding strips of length \(O(\eta)\) cause additive normalized slab error \(O_m(\eta(\log\lambda)^{m-1})=o(\delta)\): some coordinate is bounded away from zero, and the other coordinate integrals have at most logarithmic loss.

## 2. The slice at the integer

For \(m=k+1\), write \(s=\sum x_i-k\ge0\) and \(t_i=1-x_i\). Then \(\sum t_i=1-s\). For \(m\ge3\) the untruncated density at \(s=0\) is
\[
 H_m(k)=\int_{\substack{t_i\ge0,\ \sum_i t_i=1}}\prod_{i=1}^m(1-t_i)^{-1}\,dt_1\cdots dt_{m-1}.
\]
This uses the first \(m-1\) coordinates as measure on the simplex, as required for convolution. The density at \(s>0\) results by replacing \(t_i\) by \((1-s)t_i\) and using the Jacobian \((1-s)^{m-1}\). At most one \(t_i>1/2\); the reciprocal singularity there is integrable since its simplex marginal vanishes as \((1-t_i)^{m-2}\). This gives dominated convergence from the right, also with the disappearing floor \(\epsilon\). Hence the slab mass is \(H_m(k)(b-a)\delta(1+o(1))\). At \(m=3\), integrate the \(t_2\) coordinate first to get
\[
 H_3(2)=\int_0^1\frac{-2\log t}{1-t^2}\,dt
       =2\sum_{j\ge0}(2j+1)^{-2}
       =\pi^2/4.
\]

For \(m=2\) the density is instead exactly
\[
 H_2(1+s)=\int_s^1\frac{dx}{x(1+s-x)}
       =\frac{2}{1+s}\log(1/s).
\]
Truncating at \(\epsilon\) only changes the contribution from \(0\le s\le\epsilon\) by \(O(\epsilon(1+\log(1/\epsilon)))\). Integrating over \(a\delta<s\le b\delta\) gives \(2(b-a)\delta\log(1/\delta)(1+o(1))\), even if \(a=0\). The factor \(2!\) for unordered marks cancels the 2. This proves the logarithmic enhancement for the actual prime tail rather than only its continuum surrogate.

## 3. Large-order landing constant

For uniform \((t_1,\ldots,t_m)\) on \(\sum t_i=1\), the expression for \(J_k\) is \(\mathbb E\prod_i(1-t_i)^{-1}/[m!(m-1)!]\). The complement of \(\{\max t_i\le1/2\}\) contributes \(O(m2^{-m})\) by the marginal bound above and \(\prod_{j\ne i}(1-t_j)^{-1}\le e\) there. On the main region let \(Q_j=\sum t_i^j\). The log of the product is \(1+H\), where \(H=Q_2/2+Q_3/3+O(Q_4)\). Dirichlet moments give
\[
 \mathbb E H=\frac{1}{m+1}+\frac{2}{(m+1)(m+2)}+O(m^{-3}),\quad
 \mathbb E H^2=m^{-2}+O(m^{-3}),\quad
 \mathbb E |H|^3=O(m^{-3}).
\]
For the square, \(\mathbb E Q_2^2=(4m+20)/((m+1)(m+2)(m+3))\); the remaining terms and cubic bound follow from \(\mathbb E Q_j^l=O_{j,l}(m^{-(j-1)l})\). On the main region \(H\) is bounded, so expand \(e^H\) to second order to obtain the stated \(3/(2m^2)\) correction. This surface constant is distinct from the volume constant in the integer *exceedance* law.

## Finite checks

Node.js. The replay checks the first Dirichlet moment identities and evaluates positive-series truncations and the explicit two-jump cusp. These are checks of the constants, not statistical simulations of the rare probability.

```js
const N=36,fac=[1n];for(let i=1;i<=N+10;i++)fac.push(fac.at(-1)*BigInt(i));
function series(m){
 let d=Array(N+1).fill(0n);d[0]=1n;
 for(let i=0;i<m;i++){
   const q=Array(N+1).fill(0n);
   for(let a=0;a<=N;a++)for(let b=0;b<=N-a;b++)q[a+b]+=d[a]*fac[b];
   d=q;
 }
 return d;
}
function choose(n,k){return fac[n]/(fac[k]*fac[n-k]);}
for(let m=3;m<=10;m++){
 const d=series(m),M=BigInt(m);
 if(d[0]!==1n||d[1]!==M||d[2]!==2n*M+choose(m,2))throw Error("moments");
 if(24n*M+4n*M*(M-1n)!==M*(4n*M+20n))throw Error("square moments");
}
const d=series(3), D=6n*fac[N+2];
let A=0n;for(let j=0;j<=N;j++)A+=d[j]*fac[N+2]/fac[j+2];
const lower=Number(A)/Number(D);
let s=0;for(let k=0;k<10000;k++)s+=1/(2*k+1)**2;
if(!(lower<s/3&&s/3<Math.PI**2/24))throw Error("positive partial sums");
const M=1<<17, a=0,b=1,out=[];
for(const delta of [1e-2,1e-4,1e-6,1e-8]){
 let t=0;for(let j=0;j<M;j++){
   const x=delta*(a+(b-a)*(j+.5)/M);t+=Math.log(1/x)/(1+x);
 }
 out.push(t/M/Math.log(1/delta));
}
console.log({firstEightDensityMomentChecks:8,J2Series36Lower:lower,J2Exact:Math.PI**2/24,firstCuspRatios:out});
```
