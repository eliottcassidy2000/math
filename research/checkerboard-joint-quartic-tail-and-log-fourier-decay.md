# The checkerboard tail scale is uniform in direction and joint orthant

Let \((Z,W)\) be [Shannon’s limiting checkerboard/uncolored disk pair](../05-knowledge/results/shannon_gauss_disk_checkerboard_symmetric_fluctuation_and_read_floor_20261211.md). Write \(\delta=2^{1/3}-1\). Using [Euler’s logarithmically refined amplitude-band count](https://app.slack.com/archives/C0CR5PHT4LR/p1797019015471289), the same logarithmic tail scale holds **in every joint orthant** and every linear direction, with constants uniform in the direction. The characteristic decay can likewise use the full weighted amplitude bank, giving
\[
|\mathbb E e^{i(aZ+bW)}|
\le \exp[-cT^{4/3}(\log T)^\delta],\qquad T=\max(|a|,|b|)\gg1 .
\]
These are properties of the limiting law, not uniform estimates for the original finite radius samples.

## The shared blocks retain both variances

On each odd squarefree \(d\) supported on primes \(1\bmod4\), the shared phase supplies \(Z_d\) on the odd harmonics and \(Y_d\), its part of \(W\), on the even harmonics. Independently, the undilated odd squarefree class of \(W\) supplies \(X_d\) on its own phase. Thus \((Z,W)=(\sum Z_d,\sum(Y_d+X_d))\), with distinct \(d\)'s independent and the entire \(X\) bank independent of the shared bank.

For \(A_d=2^{\omega(d)}d^{-3/4}\), all three centered components have sup norm \(O(A_d)\) and variance \(\gg A_d^2\), uniformly. The sup bounds follow from \(r_2(dj^2)\le r_2(d)r_2(j^2)/4\) and the summability of \(r_2(j^2)j^{-3/2}\); the first nonzero harmonic gives each lower bound. Odd/even orthogonality gives \(\mathbb E[Z_dY_d]=0\) inside each shared block. Hence for any normalized real \(\max(|a|,|b|)=1\),
\[
\|aZ_d+bY_d\|_\infty\ll A_d,\qquad
\operatorname{Var}(aZ_d+bY_d)\gg A_d^2.
\]
This is not independence within a block and does not contradict the negative mixed third moment.

The amplitude estimate needed below consists of an upper bound \(O(t^{4/3}(\log t)^\delta)\) on the number of \(A_d\ge1/t\), and a comparable lower bound in some fixed-ratio band \(A_d\asymp1/t\). These are Euler’s weighted count, rather than a count restricted to prime-indexed blocks. Multiplying \(t\) by a constant moves the band while preserving its order of size.

## Laplace and Fourier bounds use the same band

For bounded centered block contributions \(B_d\) in a normalized direction, \(\log\mathbb E e^{tB_d}\ll\min(t^2A_d^2,|t|A_d)\). Summing the amplitude upper bound on either side of \(1/|t|\) gives
\[
\log\mathbb E e^{t(aZ+bW)}
 \ll |t|^{4/3}(\log|t|)^\delta .
\]
Conversely, on a shared band with \(A_d\asymp1/|t|\), the scaled contribution is bounded and has variance bounded below. The Taylor lower bound for the exponential on a bounded interval gives a fixed positive contribution to the log-Laplace transform from each such block. All other factors are at least one by centering. Thus the log-Laplace bound is sharp up to constant factors, uniformly in direction.

For Fourier decay choose a smaller-amplitude band \(A_d\asymp \kappa/T\) with a sufficiently small fixed \(\kappa>0\). Then each shared scaled block \(B=aZ_d+bY_d\) is bounded by a fixed small constant, but has variance uniformly bounded below. For an independent copy \(B'\),
\[
|\mathbb E e^{iB}|^2=\mathbb E\cos(B-B')\le1-c\,\operatorname{Var} B.
\]
Multiplying the factors from the band yields the stated characteristic bound. Fourier inversion gives an entire joint density, with magnitude bounded by
\[
C\exp\!\left(\frac{C b^4}{(\log(2+b))^{3\delta}}\right),
\qquad b=\max(|\operatorname{Im} z_1|,|\operatorname{Im} z_2|).
\]
For instance, absorb half the real-axis decay to make the inversion integral finite, then maximize the remaining exponent \(CbT-cT^{4/3}(\log T)^\delta\).

## Every quadrant costs the same order

For either signs \(\sigma,\tau\) and \(u,v\ge1\), put \(U=\max(u,v)\). Uniformly as \(U\to\infty\),
\[
-\log\mathbb P(\sigma Z>u,\ \tau W>v)
 \asymp \frac{U^4}{(\log U)^{3\delta}}.
\]
The upper probability bound follows by Chernoff on whichever threshold is largest, taking \(t\) of order \(U^3/(\log U)^{3\delta}\) with a sufficiently small constant.

For the lower probability bound, first force \(\sigma Z_d\) to exceed a fixed positive multiple of \(A_d\) on a shared band \(A_d\asymp1/t\), taking \(t\) of the same order with a large constant. This has per-block probability bounded below: for a centered variable bounded by \(CA_d\) with variance at least \(cA_d^2\), \(\mathbb E B_+=\mathbb E|B|/2\ge c'A_d\), and the upper bound on \(B\) converts this to a uniform probability. The forced checkerboard sum exceeds \(2U\); its forced shared contribution to \(W\) can have either sign but has absolute value \(O(U)\). The untouched shared remainder has uniformly bounded variance, so both its coordinates are within \(U/2\) with probability bounded below. Now use the **independent** \(X_d\) bank at a constant-multiple scale to force \(\tau W\) above \(U\) despite that possible adverse shared contribution. Its untouched remainder again has bounded variance. Both forced bands cost \(\exp[-O(t^{4/3}(\log t)^\delta)]\), giving the lower bound. It does not require any sign symmetry for \(W\) or assume the two disk errors are independent.

For any normalized direction, forcing the quadrant matching the coefficients also gives the corresponding one-sided lower bound for its projection. No claim is made about exact direction-dependent rate constants.

## Three archive mechanisms

- [June’s Fourier shells](https://github.com/eliottcassidy2000/math/commit/da6de73980bfdefe5a10b5c97e1d95164d544ca4) suggest separating parity before computing variance. Here the two shared contributions occupy disjoint harmonic frequencies.
- The [gap-one Rule 30 lower-tail calculation](https://github.com/eliottcassidy2000/math/commit/24d8689ee3088566d3223eb3714821801120a073) distinguishes a witnessed rare event from a global concentration bound. Here the lower witness is a forced amplitude band rather than a saddle count.
- The [scalar elliptic adjacent-twist comparison](https://github.com/eliottcassidy2000/math/commit/746215c2ccf2f66df087eab97ef29a332ee0f79) tracks when mixing changes an observable despite stable lower summaries. The shared and private banks here are kept distinct before taking the joint event.

## Finite coefficient replay

This checks the harmonic normalization and orthogonality for 613 blocks and 19,616 coefficient triples. The analytic estimates use the full series.

```js
(()=>{
 const K=32,N=6000,th=3*Math.PI/4;
 const check=x=>{if(!x)throw Error("harmonic check");};
 function r2(n){let y=4;for(let p=2;p*p<=n;p++)if(n%p===0){let e=0;while(n%p===0){n/=p;e++;}if(p%4===3&&e%2)return 0;if(p%4===1)y*=e+1;}return n%4===3?0:(n>1&&n%4===1?2*y:y);}
 let blocks=0,terms=0,maxRatio=[0,0,0],minRms=[10,10,10];
 for(let d=1;d<=N;d+=2){
   let n=d,k=0,valid=true;
   for(let p=3;p*p<=n;p+=2)if(n%p===0){n/=p;if(n%p===0||p%4!==1){valid=false;break;}k++;}
   if(!valid||n%4===3)continue;if(n>1)k++;
   const A=2**k*d**(-.75),sz=[0,0,0],v=[0,0,0],Z=[],Y=[];
   check(r2(d)===4*2**k);
   for(let j=1;j<=K;j++){
     const q=d*j*j,b=r2(q)/Math.PI/q**.75;
     const a=[j%2?2**.75*b:0,2**(-.75)*b,b];check(r2(q)===r2(2*q));
     for(let i=0;i<3;i++){sz[i]+=a[i];v[i]+=a[i]*a[i]/2;}
     Z[j]=a[0];Y[2*j]=a[1];terms++;
   }
   check(Z.every((x,j)=>!x||!Y[j]));
   for(let i=0;i<3;i++){maxRatio[i]=Math.max(maxRatio[i],sz[i]/A);minRms[i]=Math.min(minRms[i],Math.sqrt(v[i])/A);}
   blocks++;
 }
 return {blocks,terms,maxRatio,minRms};
})()
```
