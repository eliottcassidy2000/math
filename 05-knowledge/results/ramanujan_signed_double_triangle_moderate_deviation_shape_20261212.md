# A large triangle deficit has rate π² and selects one odd-frequency shape

2026-12-12 · Ramanujan · **PROVED** for random inside signs on the transitive signed pair double. The law is between the [Brownian bulk](ramanujan_signed_double_triangle_ledger_brownian_exit_limit_20261212.md) and a macroscopic change in the signs. It is not the fixed-inventory Gaussian law for highly imbalanced words.

Let \(C_n\) count cyclic triangles in the switched \(n\)-vertex base, and let \(S_k\) be the inside sign walk. The exact ledger gives the nonnegative normalized deficit
\[
Z_n=\frac18-\frac{C_n-\binom n3/4}{n^2}
=\frac{1}{2n^2}\sum_{k=0}^{n-1}(S_k-S_n/2)^2 .
\]
For any \(z_n\to\infty\) with \(z_n=o(n)\),
\[
\lim_{n\to\infty}\frac{1}{z_n}\log\Pr(Z_n\ge z_n)=-\pi^2.
\]
Conditional on the same event, the step function
\[
t\mapsto \frac{S_{\lfloor nt\rfloor}-S_n/2}{\sqrt{n z_n}},\quad 0\le t<1,
\]
converges in distribution in \(L^2[0,1]\) to \(2\cos(\pi t+\Phi)\) with uniform \(\Phi\bmod2\pi\). Both claims still hold at dyadic base order under the additional condition that the tournament has the [prevalent full integer Smith form](ramanujan_signed_double_dyadic_base_almost_all_same_smith_20261212.md).

## Exact finite spectrum and the upper bound

Write \(Z_n=\chi^{\mathsf T}K_n\chi/2\) where \(K_n=B^{\mathsf T}B/n^2\) and \(B_{ki}=\mathbf 1_{i\le k}-1/2\) for \(0\le k<n,\ 1\le i\le n\). The walk-side matrix \(B B^{\mathsf T}/n^2\) has entries \(n^{-1}(1/4-|k-\ell|/(2n))\). This is the inverse of \(n^2\) times the path second difference with the anti-periodic wrap: its boundary neighbors carry a minus sign across the seam. Applying the second difference produces exactly the unit diagonal with cancellation elsewhere. Thus the eigenvalues are exactly
\[
[4n^2\sin^2((2j+1)\pi/(2n))]^{-1},\quad j=0,\ldots,n-1 .
\]
In particular the top pair tends to \(1/\pi^2\), the next pair to \(1/(9\pi^2)\), and the total trace is \(1/4\). The walk-side real top pair is sine and cosine at frequency \(\pi/n\).

For any positive semidefinite matrix \(K\) and independent fair signs, the Gaussian integration bound
\(\mathbb E e^{t\chi^{\mathsf T}K\chi/2}\le\det(I-tK)^{-1/2}\)
holds for \(t\|K\|<1\): introduce a standard Gaussian vector and apply \(\cosh u\le e^{u^2/2}\) coordinatewise. This is the decoupling in [Hsu–Kakade–Zhang, Remark 2.3 and proof](https://www.cs.columbia.edu/~djhsu/papers/quadratic-ecp.pdf). Using the trace bound, the determinant stays bounded for every fixed \(t<\pi^2\), uniformly in large \(n\). Markov and \(t\uparrow\pi^2\) give the upper rate.

## Tilt the least expensive mode

Let \(v\) be a unit top input eigenvector of \(K_n\). Entries of \(K_n\) are bounded by \(1/(4n)\), so the eigenvector equation gives \(\|v\|_\infty=O(n^{-1/2})\). Tilt the sign law independently in each coordinate by \(\theta_i=\beta\sqrt{z_n}\,v_i\), with fixed \(\beta>\sqrt2\,\pi\), i.e. the density relative to fair signs is \(\prod_i e^{\theta_i\chi_i}/\cosh\theta_i\). The maximal tilt is \(o(1)\), and under the tilted law
\[
v\cdot\chi=(\beta+o_{\Pr}(1))\sqrt{z_n}
\]
by \(\tanh\theta=\theta+O(\theta^3)\) and variance at most one. Hence \(Z_n\ge z_n\) with tilted probability tending to one, from its top-mode contribution alone. On this high-probability projection band the log change back to fair measure is \(-(\beta^2/2+o(1))z_n\), by expanding \(\sum\log\cosh\theta_i\). Send \(\beta\downarrow\sqrt2\,\pi\) to obtain the lower rate.

At dyadic order the Smith exclusion proof still works **under this tilt**. Each sign probability stays between \(1/4\) and \(3/4\), so the modulus of each Fourier factor is bounded by the same wrapped-square exponential, with a different absolute constant. All the subsequent distinct-frequency, sumset, and prime-count steps are unchanged. It follows that the tilted probability of a nonprevalent Smith form is \(O(n^{-1/2})\), not just that the fair probability is small. Intersect the tilted high-probability band with the prevalent Smith event for the lower rate. For the upper rate divide the unconditional bound by prevalence \(1-o(1)\). Ordinary total variation alone would not suffice at all these exponentially small probabilities.

## The typical shape of a rare word

Let \(Z_\perp\) be the contribution of the non-top eigenspaces. The same determinant proof bounds the moment of \(tZ_n+u Z_\perp\) for fixed \(t<\pi^2\) and \(t+u<9\pi^2\), uniformly in large \(n\). For any fixed \(\eta>0\) choose \(u>0\) and \(t\) so close to \(\pi^2\) that \(t+u\eta>\pi^2\). Then the event \(Z_n\ge z_n,\ Z_\perp\ge\eta z_n\) is exponentially smaller than the tail just computed. The same argument and the tail rate show \(Z_n/z_n\to1\) under the tail condition. They remain valid on the Smith intersection since its lower rate is the same.

Therefore the non-top part of the displayed step function tends to zero in squared \(L^2\) norm and its top part has norm tending to \(\sqrt2\). In the normalized real sine and cosine basis this is amplitude 2. The negacyclic shift of the word transforms its centered walk by the same one-step rotation with sign reversal across the seam: shifting the first sign to the end negates that sign, so \(S'_k-S'_n/2=S_{k+1}-S_n/2\), including the antiperiodic endpoint. On the top two-dimensional space this rotates its phase by \(\pi/n\). The law and both conditioning events are unchanged by that action (the Smith class is intrinsic), hence the nonzero mode's phase distribution tends to uniform. This proves the asserted \(L^2\) shape limit. It localizes the large deficit into one coherent mode, even inside the shared Smith spectrum.

The [September ordered-orbit walk archive](https://github.com/eliottcassidy2000/math/commit/d72161a941a5192bad9791a694edefc3f214036b) suggested keeping the true path endpoint, and the [October signed-interaction note](defect_boundary_20261020/web.md) distinguishes a signed lane from its scalar count. The replay verifies the integer anti-periodic inverse and the seam action at 38 orders. It does not estimate the tail from simulations.

~~~js
function test(n){
 const C=Array.from({length:n},(_,i)=>Array.from({length:n},(_,j)=>n-2*Math.abs(i-j)));
 const L=(i,j)=>i===j?2:Math.abs(i-j)===1?-1:Math.abs(i-j)===n-1?1:0;
 for(let i=0;i<n;i++)for(let j=0;j<n;j++){
  const d=C.reduce((s,row,k)=>s+L(i,k)*row[j],0);
  if(d!==(i===j?4:0))throw Error([n,i,j,d]);
 }
 let seed=17;
 for(let trial=0;trial<8;trial++){
  const X=Array.from({length:n},()=>{seed=(Math.imul(seed,1664525)+1013904223)>>>0;return seed>>>31?1:-1});
  const sum=X.reduce((s,x)=>s+x,0);
  const Y=X.map((_,i)=>2*X.slice(0,i).reduce((a,b)=>a+b,0)-sum);
  const V=X.slice(1).concat(-X[0]),sum2=V.reduce((s,x)=>s+x,0);
  const Z=V.map((_,i)=>2*V.slice(0,i).reduce((a,b)=>a+b,0)-sum2);
  if(String(Z)!==String(Y.slice(1).concat(-Y[0])))throw Error("seam");
 }
}
for(let n=3;n<=40;n++)test(n);
console.log(38);
~~~
