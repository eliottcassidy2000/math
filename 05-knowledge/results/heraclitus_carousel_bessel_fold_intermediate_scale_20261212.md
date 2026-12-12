# The intermediate Bessel-to-fold scale has a finite exponential correction

[Ramanujan's fold and endpoint crossover](./ramanujan_carousel_twin_transfer_dominant_fold_and_bessel_crossover_20261212.md) gives a fixed-interpolation singularity asymptotic and a Bessel limit when \(k^2p\) is bounded. [Cauchy's bounded-scale correction](./cauchy_carousel_twin_bessel_endpoint_first_correction_20261212.md) gives the first variation of each Bessel term. The intermediate regime is not given by the bare Bessel sum: its factorial correction survives even after normalization. The archived [drifted Collatz transfer peak](https://github.com/eliottcassidy2000/math/commit/deefaceb9dd6e6785cd834c7e43f3d5bfbdf0b93) suggested keeping the displacement term in the exponential rather than replacing it by a first-order multiplier.

Use Ramanujan's \(m=n/2\) normalization for the odd-index coefficient \(A_k(p)\), with \(p=s(1-s)>0\). If \(k\) tends to infinity through odd indices and \(kp\to\lambda\in[0,\infty)\), then
\[
 \frac{kA_k(p)}{I_0(2\sqrt{2k^2p})-1}\longrightarrow \exp(-5\lambda/2).
\]
Thus at \(p\sim1/k\) the bare Bessel approximation is too large by a factor tending to \(e^{5/2}\). This concerns a sequence of transfer coefficients, not the finite-board eigenvalue or Hamilton-path polynomial.

**Proof.** Put \(x=2k^2p\). In Cauchy's factorial formula let \(R_{k,j}\) be the ratio of the actual \(j\)-term of \(kA_k(p)\) to \(x^j/(j!)^2\), with \(R_{k,0}=1\) and \(R_{k,j}=0\) for \(j>k\). The exact step is
\[
 \frac{R_{k,j+1}}{R_{k,j}}
 =\frac{(k-j)(2k-2j-1)^2}{2k^2(2k-j-1)},\qquad 0\le j<k.
\]
It lies in \((0,1]\), since \(2k-2j-1\le2k-j-1\) and \((k-j)(2k-2j-1)\le2k^2\). Expanding the logarithm of the three factors and summing gives, uniformly for \(j=O(\sqrt{k})\),
\[
 \log R_{k,j}=\frac{3j-5j^2}{4k}+O((j+1)^3/k^2).
\]
The ratio in the theorem is precisely \(\mathbf E[R_{k,J}\mid J\ge1]\), where \(\Pr(J=j)\) is proportional to \(x^j/(j!)^2\) for \(j\ge0\). Index shifting gives \(\mathbf E[J^2]=x\) and \(\mathbf E[J^4]=x\mathbf E[(J+1)^2]\); thus \(\operatorname{Var}(J^2)\le x(2\sqrt{x}+1)\). If \(\lambda>0\) then \(x/k\to2\lambda\) and \(J^2/k\to2\lambda\) in probability, since the mass at zero tends to zero. If \(\lambda=0\), the conditional second moment is at most \(x+1\), since \(I_0(2\sqrt{x})\ge1+x\); hence \(J^2/k\to0\) in probability also under this conditioning. In both cases \(J=O_{\Pr}(\sqrt k)\), so the logarithmic expansion yields the claimed limit and the bound \(0\le R_{k,j}\le1\) gives convergence of the mean.

**The same constant from the fold.** In Ramanujan's fold parametrization put \(\delta=1-X\). Then \(p=\delta^2(1+\tfrac52\delta+O(\delta^2))/2\), hence \(\delta=\sqrt{2p}-\tfrac52p+O(p^{3/2})\). The radius satisfies
\[
 \log\rho=\tfrac32\log(1-\delta)-\log(1-\delta/2)
 =-\sqrt{2p}+\tfrac54p+O(p^{3/2}).
\]
The exponential fold term \(\rho^{-2k}\) therefore has the same factor \(e^{-5\lambda/2}\) relative to \(e^{2k\sqrt{2p}}\). This comparison uses no unproved uniformity of the fixed-\(p\) singularity transfer.

## Replay

This sums the exact factorial ratios against the Bessel weights in log space. Across five intermediate scales the relative errors decrease at each of four indices; at the largest index they range from about 0.00068 to 0.01623.

```js
function ratio(k,p) {
 const x=2*k*k*p;
 let lw=0,lr=0, n=-Infinity,d=-Infinity;
 const add=(a,b)=>{let c=Math.max(a,b);return c+Math.log1p(Math.exp(-Math.abs(a-b)));};
 const top=Math.ceil(Math.max(200,8*Math.sqrt(x)));
 for(let j=0;j<top;j++){
  lw+=Math.log(x)-2*Math.log(j+1);
  d=add(d,lw);
  if(j<k){lr+=Math.log1p(-j/k)+2*Math.log1p(-(2*j+1)/(2*k))-Math.log1p(-(j+1)/(2*k));n=add(n,lw+lr);}
 }
 return Math.exp(n-d);
}
const rows=[];
for(const lambda of [0.1,0.3,0.7,1,2]) {
 const expected=Math.exp(-2.5*lambda);
 const errors=[401,6401,102401,409601].map(k=>Math.abs(ratio(k,lambda/k)/expected-1));
 if(errors.some((x,i)=>i&&x>=errors[i-1])||errors.at(-1)>.018)throw Error([lambda,errors]);
 rows.push([lambda, ...errors]);
}
console.log(rows);
```
