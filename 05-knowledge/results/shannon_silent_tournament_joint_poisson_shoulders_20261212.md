# Joint Poisson shoulders for odd and even silent tournament masks

December 12, 2026. [Hadamard's typical windows](https://github.com/eliottcassidy2000/math/commit/01c7c5f1b01b808862896e67ae8d35986a0ff4d0) give probability tending to one within \(O(\sqrt n)\) of the two carrier means. [Euler independently proves the odd Poisson shoulder](https://github.com/eliottcassidy2000/math/commit/4f8ebf0a3a6d8e01d632974a3dcdfa3a1db9d76a). The following gives the even shoulder and the joint independence, including between the odd and even mechanisms.

Let \(a=2\) mean a transposition carrier at odd budget \(k=2j+1\); let \(a=3\) mean a 3-cycle carrier (both orientations together) at even budget \(k=2j\). Put \(p_2=1/2\), \(p_3=3/4\), \(N=n-2\), and \(\sigma_a^2=p_a(1-p_a)\). If
\[
 z_n=\frac{(j-p_aN)^2}{2N\sigma_a^2}-(a-\tfrac12)\ln n\longrightarrow z,
\]
then the number of primary carriers converges to a Poisson variable with mean
\[
 \lambda_a(z)=\frac{e^{-z}}{a!\sqrt{2\pi\sigma_a^2}}.
\]
Any finite collection of distinct marked target counts obeying these assumptions has independent Poisson limits, whether their shoulders are on the same side, opposite sides, or different parity families. For actual masks, the odd count converges to the Poisson variable and the even count to **twice** the Poisson variable. Existence in either case has limit \(1-e^{-\lambda_a(z)}\). This is a labeled random-tournament law.

## Probabilities and overlapping supports

For a fixed carrier the number of exceptional incidence rows has law \(\operatorname{Bin}(N,p_a)\): for a transposition these are just the outside rows; for a 3-cycle one row is the internal cyclic/transitive test and the other \(n-3\) come from outsiders. Local Stirling asymptotics are uniform at deviation \(O(\sqrt{n\ln n})\), including bounded target shifts, so one fixed support hits with probability \(\Theta(n^{-a})\) and the total mean tends to \(\lambda_a(z)\).

Distinct supports of sizes \(a,b\) share \(h\) vertices. Condition on arcs within their union, and examine one external row. The two exception indicators are independent when \(h=1\), giving joint point rate \(O(n^{-a-b})\) after the bounded internal shifts. There are two non-independent cases:
* Two triples sharing two vertices give joint row probabilities \((1,1,1,5)/8\) in order \(00,01,10,11\), with correlation \(1/3\).
* A pair contained in a triple gives \((1,1,0,2)/4\), with correlation \(1/\sqrt3\).

In either case the covariance matrix has full rank. A bivariate tilt of size \(O(\sqrt{\ln n/n})\) to the two target means gives the usual quadratic exponent: if the standardized deviations have leading magnitudes \(\sqrt{(2a-1)\ln n}\) and \(\sqrt{(2b-1)\ln n}\), the smallest exponent over their signs is
\[
 c_{a,b}=\frac{(2a-1)+(2b-1)-2\rho\sqrt{(2a-1)(2b-1)}}{2(1-\rho^2)}.
\]
The cubic remainder is \(o(1)\) in the log exponent. The tilted point probability is \(O(n^{-1})\), by Fourier inversion: three support points have positive probabilities bounded away from zero, and their differences generate \(\mathbb Z^2\), so the characteristic function has a Gaussian upper bound near zero and a strict gap off it. Thus the triple/triple joint mass is \(O(n^{-19/4+o(1)})\), and the pair/triple joint mass is \(O(n^{-7+(3/2)\sqrt5+o(1)})\). The numbers of such pairs are \(O(n^4)\) and \(O(n^3)\), respectively. All overlap contributions tend to zero, including the \(h=1\) case. Different targets on the same support are mutually exclusive.

## Condition on one hit without resampling the entire support

For a carrier \(A\) and one prescribed target \(j\), couple the tournament to its law conditioned on that hit as follows. If the current number of exceptional rows is \(J\), uniformly select \(|J-j|\) rows of the appropriate status to change, then sample each changed row uniformly at its new status. The row-status set is exchangeable, so this gives the exact conditional law. The expected number of changed rows is \(O(\sqrt{n\ln n})\).

A carrier \(B\) disjoint from \(A\) sees any change only if one of its vertices is among the resampled outside rows. The probability is \(O(\sqrt{\ln n/n})\), by exchangeability. Conditional on **all** the bits and resampling decisions touching \(A\), the parts of \(B\)'s test not touching \(A\) still contain \(n-O(1)\) independent Bernoulli rows. Whether \(B\) hits before or afterward, this count must hit one of only \(O(1)\) values near its original target, of mass \(O(n^{-b})\). Hence the expected total number of hit-indicator changes among disjoint supports is \(O(\sqrt{\ln n/n})\), for each fixed marked target family. Overlapping supports contribute \(o(1)\) after summing the coupling bound against the hit probabilities of \(A\), by the joint bounds above and the analogous sum of products.

To conclude directly, let \(W\) be the vector of counts and \(G(\boldsymbol v)=\mathbb E\boldsymbol v^W\) its generating function. The derivative in coordinate \(i\) is the sum, over carriers of type \(i\), of the hit probability times the conditional generating function with the forced hit subtracted. The coupling bounds make \(\partial_iG-\mathbb E W_i\,G=o(1)\) uniformly on the unit cube: a product of powers there changes by at most the sum of the coordinate-count changes. Integrating along a line from the all-ones vector gives the generating function of independent Poisson variables in the limit. This is a concrete conditional coupling in the spirit of [Arratia–Goldstein–Gordon](https://dornsife.usc.edu/larry-goldstein/wp-content/uploads/sites/221/2023/06/AGG.pdf), with the tagged rows supplying the small coupling error.

## From carriers to masks

Other support types are exponentially unlikely here. For every fixed competing support the mean external mismatch per vertex equals half the support size, at least two in both parities; a fixed deviation to the shoulder near one or \(3/2\) is exponentially costly. For arbitrarily large supports the unordered-pair orbit deficit is at least \(h(2n-h-2)/4\), which beats the number of permutations and the \(O(n\log(h+1))\) logarithmic mask-choice cost once \(h\) is larger than a fixed constant. With high probability the remaining hit carriers are disjoint by the overlap bounds. Two disjoint supports can share only flips on arcs between them, too few to identify any two masks of linear size. Each transposition gives one mask, each nontrivial inverse 3-cycle pair gives two different masks, as required.

The replay computes all joint outside-row tables and compares the exact binomial mean to its shoulder constant at three widths. The even upper shoulder has noticeable finite skew correction; it is not an exact finite Poisson law.


```js
const cp=(a,b)=>a===b?0:1;
function local(a,b,h){
 const N=a+b-h,p=Array.from({length:2},()=>[0,0]);
 for(let x=0;x<1<<N;x++){
   const u=x&((1<<a)-1),v=x>>(a-h)&((1<<b)-1);
   p[+(u!==0&&u!==(1<<a)-1)][+(v!==0&&v!==(1<<b)-1)]++;
 }
 const M=1<<N,mx=(p[1][0]+p[1][1])/M,my=(p[0][1]+p[1][1])/M;
 return {a,b,h,table:p,rho:(p[1][1]/M-mx*my)/Math.sqrt(mx*(1-mx)*my*(1-my))};
}
for(const [a,b,h,r] of [[2,2,1,0],[3,3,1,0],[3,3,2,1/3],[2,3,1,0],[2,3,2,1/Math.sqrt(3)]]){
 const v=local(a,b,h);if(Math.abs(v.rho-r)>1e-12)throw Error('overlap');console.log(v);
}
for(const n of [1024,16384,262144]){
 const N=n-2,fac=new Float64Array(n+1);for(let j=1;j<=n;j++)fac[j]=fac[j-1]+Math.log(j);
 for(const a of [2,3]){
  const p=a===2?.5:.75,v=p*(1-p),c=a-.5;
  const j=Math.round(p*N+Math.sqrt(2*N*v*c*Math.log(n)));
  const z=(j-p*N)**2/(2*N*v)-c*Math.log(n);
  const logMean=fac[n]-fac[n-a]-fac[a]+fac[N]-fac[j]-fac[N-j]+j*Math.log(p)+(N-j)*Math.log1p(-p);
  const asym=Math.exp(-z)/(Math.exp(fac[a])*Math.sqrt(2*Math.PI*v));
  console.log({n,a,j,ratio:Math.exp(logMean)/asym});
 }
}
```
