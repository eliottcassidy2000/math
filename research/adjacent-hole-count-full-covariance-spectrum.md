# The whole covariance of local adjacency in the surviving hole process

[Heraclitus's slow-mode overlap](https://github.com/eliottcassidy2000/math/commit/12609d96b48fc3fbb7b09e3db1a6e5a0f6e419ee) gives one exact amplitude for the number \(A(H)\) of adjacent hole pairs. Here is **every** nonzero amplitude, the separation-one case of [Hardy's concurrent all-distance pair-probe formula](https://github.com/eliottcassidy2000/math/commit/c1c4964c608cb7e462a9bced87d4f1a512c0ab6c). In particular, at fixed positive density the normalized adjacency covariance varies on lag \(n\), even though the slowest contributing mode decays on lag \(n^2\). This is the stationary fixed-rank Doob chain for the canonical adjacent edit, with the squared-chord law. It is not the one-power endpoint law or a theorem about the stochastic rank order of arbitrary banks.

## Exact two-pair spectrum

Let \(G\) be the centered consecutive block of \(k\) twisted Fourier frequencies, numbered \(0,\ldots,k-1\) within an \(n\)-point index set. Put
\[
z_j=\exp(2\pi i(j-(k-1)/2)/n),\quad
D=\sum_{j\in G}z_j,\quad L=k+D .
\]
The Fourier wedge at index set \(I\) gives Doob eigenvalue \((k+\sum_{j\in I}z_j)/L\), up to conjugation depending on the direction convention. Write
\[
\Delta_{pqrs}=z_p+z_q-z_r-z_s,\qquad
w_{pqrs}=\frac{16}{n^2}\sin^2\frac{\pi(p-q)}n\sin^2\frac{\pi(r-s)}n.
\]
Then the stationary covariance at integer lag \(t\) is
\[
\operatorname{Cov}(A_0,A_t)=
\sum_{\substack{p<q\in G,\ r<s\notin G\\p+q\equiv r+s\pmod n}}
w_{pqrs}\left(1-\frac{\Delta_{pqrs}}{L}\right)^t .
\]
The sum is real by conjugate pairing. This selects two-removed/two-inserted excitations at exactly zero total momentum, at every density.

To prove it, conjugate the Doob operator by the ground wedge, as in the cited overlap calculation. Multiplication by \(A\) is a sum of two-body diagonal potentials: one for each unordered pair of coordinates that are neighbors. Between two Fourier wedges, expanding the determinants along the two selected coordinates forces the other \(k-2\) frequency labels to agree, by orthogonality. Thus multiplication by \(A\) cannot link wedges that differ in more than two slots. A one-slot change has nonzero momentum and is forbidden by rotation invariance. Away from the ground state, only two-slot changes remain. For such a change there is a unique remaining common wedge, and, up to the sign of reordering, the matrix element is the two-particle matrix element. This is the usual two-body determinant reduction (compare [Walraven's derivation](https://staff.fnwi.uva.nl/j.t.m.walraven/walraven/Publications_files/2025-AtomicPhysics-online.pdf#page=219)). On the adjacent pair \(x,x+1\), the normalized two-frequency determinant is \(n^{-1}(z_p z_q)^x(z_q-z_p)\). The wrap contributes in the same way, since the common twist cancels in the product of two determinants. Summing over \(x\) gives
\[
\frac1n(z_q-z_p)\,\overline{(z_s-z_r)}\,
{\bf 1}_{p+q=r+s\bmod n}.
\]
Taking its squared modulus yields \(w\). The centered covariance removes the unchanged ground wedge, and normality then makes covariance the indicated spectral sum. The mean is \((k^2-D^2)/n\) by the nearest-neighbor two-by-two projection minor. Taking \(p,q\) to be the two ground edges and \(r,s\) to be their two exterior neighbors recovers Heraclitus's overlap exactly.

## Dense-scale limit and integrated covariance

Let \(k/n\to\sigma\in(0,1)\), \(J_\sigma=[-\sigma/2,\sigma/2]\) on \(\mathbb R/\mathbb Z\), and \(c_\sigma=\sigma+\sin(\pi\sigma)/\pi\). For torus coordinates \(x,y,r\), put \(u=x+y-r\), \(E(x)=e^{2\pi i x}\),
\(\Delta=E(x)+E(y)-E(r)-E(u)\), and
\[
b(x,y,r)=\sin^2\pi(x-y)\sin^2\pi(r-u).
\]
Integrals below range over \(x,y\in J_\sigma,\ r,u\notin J_\sigma\). For fixed \(\tau\ge0\),
\[
\frac{\operatorname{Cov}(A_0,A_{\lfloor n\tau\rfloor})}{n}
\longrightarrow
4\Re\int b(x,y,r)e^{-\tau\Delta/c_\sigma}\,dx\,dy\,dr .
\]
Indeed count ordered removed and inserted pairs, divide by four, and use momentum to determine the fourth coordinate. This leaves a three-dimensional Riemann sum; coincident indices and interval endpoints have zero limiting measure. Uniformly over the frequency sets, \(L/n\to c_\sigma>0\) and the powers converge to the displayed exponential. The variance limit at \(\tau=0\) is positive: one can take opposite momenta strictly inside the Fermi arc and a different opposite pair strictly outside, then vary them in an open set with both sine factors nonzero. The limiting normalized covariance tends to zero with \(\tau\), by dominated convergence since \(\Re\Delta>0\) off the boundary on the integration region.

There is also a finite, positive integrated limit:
\[
\frac1{n^2}\sum_{t\ge0}\operatorname{Cov}(A_0,A_t)
\longrightarrow 4c_\sigma\int b(x,y,r)\Re\frac1{\Delta}\,dx\,dy\,dr.
\]
For the finite chain sum the geometric series on each nonconstant mode, giving \(L/\Delta_{pqrs}\). To justify the singular Riemann sum, choose the cutoff in the middle of the gap between ground and exterior frequencies. The real part of \(\Delta_{pqrs}\) is the sum of four nonnegative cosine-distance terms to that cutoff. With density in a compact subinterval of \((0,1)\), each removed frequency at inward index depth \(j\) contributes at least \(c(1+j)/n\) for a fixed \(c>0\): near the cutoff the cosine derivative is bounded away from zero, and the same linear lower bound extends by compactness to the center of the arc. Thus when \(\Re\Delta_{pqrs}\le\eta\), the two inward depths \(i,j\) satisfy \(i+j+1=O(\eta n)\), and \(1/|\Delta_{pqrs}|=O(n/(1+i+j))\). For each depth shell \(i+j=h\) there are \(O(h+1)\) removed pairs (two possible edges for each depth), and at most \(n\) choices for one inserted frequency. After normalization by \(n^3\) the corresponding total is \(O(\eta)\). This gives uniform integrability and proves the limit. Positivity follows from the open region just used and \(\Re(1/\Delta)>0\) in the interior.

Thus the slowest shape mode is genuinely visible, but its squared overlap is \(O(n^{-2})\) and its gap is \(\Theta(n^{-2})\) at fixed density. It contributes only \(O(1)\) to the integrated covariance, versus \(\Theta(n^2)\) in total. The longest visible relaxation time alone does not predict the typical decorrelation time for this local statistic.

## Direct check

The spectral identity is exact. The following independent numerical check compares it to direct Doob evolution at five lags for all interior ranks on cycles through 11 (180 comparisons).

```js
(() => {
const P=Math.PI,phase=(j,n,k)=>2*P*(j-(k-1)/2)/n;
let checks=0;
for(let n=4;n<=11;n++)for(let k=2;k<=n-2;k++){
 const ground=Array.from({length:k},(_,i)=>i), all=Array.from({length:n},(_,i)=>i);
 const N=1<<n, entries=[];const W=new Float64Array(N),aa=new Float64Array(N);
 let norm=0,mean=0;
 for(let x=0;x<N;x++){
  const h=all.filter(i=>x>>i&1);if(h.length!==k)continue;
  let v=1;for(let i=0;i<k;i++)for(let j=0;j<i;j++)v*=2*Math.sin(P*(h[i]-h[j])/n);
  W[x]=v;aa[x]=h.filter(j=>x>>((j+1)%n)&1).length;entries.push([x,h]);norm+=v*v;mean+=v*v*aa[x];
 }
 mean/=norm;
 const co=all.map(j=>Math.cos(phase(j,n,k))),si=all.map(j=>Math.sin(phase(j,n,k)));
 const D=ground.reduce((z,j)=>z+co[j],0),L=k+D,pairs=[];
 for(let p=0;p<k;p++)for(let q=p+1;q<k;q++)for(let r=k;r<n;r++)for(let s=r+1;s<n;s++)if((p+q-r-s)%n===0){
  const ar=1-(co[p]+co[q]-co[r]-co[s])/L,ai=-(si[p]+si[q]-si[r]-si[s])/L;
  const w=16/n**2*Math.sin(P*(p-q)/n)**2*Math.sin(P*(r-s)/n)**2;
  pairs.push({ar,ai,w,rr:1,ri:0});
 }
 let u=aa.map(x=>x-mean),fwd=[];
 for(let t=0;t<=4;t++){
  const direct=entries.reduce((z,[x])=>z+W[x]**2*(aa[x]-mean)*u[x],0)/norm;
  const spectral=pairs.reduce((z,e)=>z+e.w*e.rr,0);
  if(Math.abs(direct-spectral)>1e-10)throw Error(JSON.stringify({n,k,t,direct,spectral}));
  checks++;
  for(const e of pairs)[e.rr,e.ri]=[e.rr*e.ar-e.ri*e.ai,e.rr*e.ai+e.ri*e.ar];
  const v=new Float64Array(N);for(const [x,h] of entries){
    v[x]=k*u[x];for(const j of h){const l=(j+1)%n;if(!(x>>l&1)){const y=x^(1<<j)^(1<<l);v[x]+=W[y]/W[x]*u[y];}}
    v[x]/=L;
  }u=v;
 }
}
return checks;
})()
```

## Archive bridges

- [Signed tournament partition functions](https://github.com/eliottcassidy2000/math/commit/f806dda8de9ccd80a508973ceb5224d30ae098c3) suggested retaining the determinant and its two exchanged edge frequencies instead of reading only the eigenvalue.
- [Four-slot factorial moments](https://github.com/eliottcassidy2000/math/commit/0bf6457c78dea73326e20bd1d3b20dd93ca127de) suggested counting marked quadruples with their exact linear constraint. Momentum drops one summation dimension here.
- [Ihara-zeta versus Hamilton-path counts](https://github.com/eliottcassidy2000/math/commit/7e3d292dc1db3fad346ac557074bf0ccff472ff5) distinguishes a slow spectral statistic from the whole observable. The exact covariance needs every nonzero weight, not merely the location of the spectral edge.
