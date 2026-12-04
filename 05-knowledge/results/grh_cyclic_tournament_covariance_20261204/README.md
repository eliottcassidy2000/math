# A common tournament transfer for the fixed-height GRH stream

Continuation of the [fixed-height coefficient and gain encoding](../automorphic_grh_tournament_chern_20261202/README.md). Status: an exact positive-semidefinite test, an ordinary tournament realization of the simultaneous time transfer, and a rigorous near-boundary result for the Riemann zeta function using its already certified zero height. Not a proof of Grand RH. We take the same pole-cleared completion \(F\), reflection, finite-order and strip hypotheses as the earlier note. For context see [Lagarias, Li coefficients for automorphic L-functions](https://doi.org/10.5802/AIF.2311), relating Li's criterion to Weil's quadratic functional.

## 1. One covariance test, not separately compiled gains

Let \(A=a+i\tau\), \(a>1\), \(d=2a-1\), and \(g=F'/F\). With
\[
s(z)=A+\frac{dz}{1-z},\qquad J(z)=d\,g(s(z)),
\]
the coefficient identity in the earlier note gives \(J(z)=d\,g(A)+\sum_{n\ge1} C_n z^n\) at zero. Extend the stream by \(C_0=2d\operatorname{Re}g(A)\), \(C_{-n}=\bar C_n\). In this normalization \(2\operatorname{Re}J\) is the real power-series extension of the corresponding formal Fourier series.

**Theorem.** The following conditions are equivalent for a fixed completion:

1. All its zeros are on the critical line.
2. Every finite Toeplitz matrix \(T_L=(C_{j-i})_{0\le i,j\le L}\) is positive semidefinite.
3. For some fixed \(K\ge0\), \(T_L\succeq -K I\) for all \(L\).
4. The sequence is realizable in the following common-transfer sense: for every finite lag horizon and precision there is a single ordinary cyclic tournament and a single complex marked vector whose Cayley transfer correlations approximate all the requested lags to that precision.

Proof: From the earlier absolutely summable expansion let \(w_\rho=1-d/(A-\rho)\). On the line, \(A-\rho-d=-\overline{A-\rho}\), and
\[
C_n=\sum_\rho \frac{d^2m_\rho}{|A-\rho|^2}\,w_\rho^n \qquad(n\ge0).
\]
For \(n=0\) use the absolutely convergent difference \(d(g(A)-g(A-d))\), which is \(C_0\) by reflection. Thus on the line the \(C_n\) are Fourier moments of a finite positive measure on the unit circle. This proves (2). Condition (2) implies (3), and the 2-by-2 principal minor with positions 0 and \(n\) in (3) gives \(|C_n|\le C_0+K\). The original fixed-height pole test proves (1) because an off-line zero gives an uncancelled pole strictly inside the disk. The common-transfer assertion is proved below.

The full automorphic statement here quantifies over all \(\pi\). It suffices to prove a lower bound on the smallest eigenvalue of the entire nested family, uniform in \(L\) but allowed to depend on \(\pi\). One does not need to prove strict positivity or find a positive margin. Entry-by-entry uncorrelated rounding is not generally positivity preserving. For an exact integer test at each \(L\), approximate all \(C_n\), \(n\le L\), by Gaussian rationals with denominator \(8(L+1)\) and complex error at most \(1/(L+1)\), preserving Hermitian symmetry. The matrix error has operator norm at most 1 by the row-sum bound. The rounded matrices plus the identity are all PSD if GRH holds; conversely if they all pass, then \(T_L\succeq-2I\) for every \(L\). Numerators can be stored by the earlier signed-gain gadgets. This does not presume that independent rounding can preserve the true kernel.

## 2. Cayley turn = a single cyclic permutation, and conversely

Let \(P\) be the cyclic permutation shift on an odd number \(m\) of sites, in row convention \(P_{i,i+1}=1\). Put
\[
S=(P-I)(P+I)^{-1}=\sum_{j=1}^{m-1}(-1)^{j+1}P^j .
\]
This follows by the finite geometric series since \(m\) is odd. For \(j\) and \(m-j\) the signs are opposite. Thus \(S\) is literally the skew adjacency of a regular tournament: the forward odd cyclic distances are the wins. Its Cayley transform \((I+S)(I-S)^{-1}\) is \(P\). In fact, if the Cayley transform of an ordinary skew tournament is a permutation, it must be a single odd cycle. A permutation without eigenvalue \(-1\) has all cycles odd; inversion of the Cayley transform is then block diagonal across cycles, which is impossible for a tournament with more than one block.

The correlations of any one marked vector \(v\) under this transfer are \(\langle v,P^n v\rangle\), with the first argument conjugated. To construct a common vector from a PSD prefix to depth \(L\), form its Fejér polynomial
\[
 f_L(\theta)=\sum_{|k|\le L}\left(1-\frac{|k|}{L+1}\right)C_k e^{-ik\theta}\ge0 .
\]
It is the quadratic form of \(T_L\) on a Fourier vector divided by \(L+1\). Set \(m=2L+1\) and give the Fourier eigenvector of \(P\) with eigenvalue \(e^{2\pi i j/m}\) squared amplitude \(f_L(2\pi j/m)/m\). Root-of-unity orthogonality gives exactly
\[
 \langle v,P^n v\rangle=\left(1-\frac{n}{L+1}\right)C_n,\quad 0\le n\le L.
\]
No zero locations are needed once the prefix test passes. Let \(L\) grow for arbitrary prescribed lag horizon and error. Conversely any such approximate common-transfer realization gives PSD at each fixed depth by closedness of the cone, since its matrix is a Gram matrix of \(v,Pv,\ldots,P^L v\). One may approximate the marks by complex rationals without changing the equivalence. Complex marks are weighted observables, not extra arcs.

Two restrictions prevent an overly simple proof. Under GRH the moment measure has infinite support, so every \(T_L\) is positive definite: a nonzero polynomial of degree at most \(L\) cannot vanish at every spectral point. Any exact model must therefore use at least \(L+1\) dimensions to depth \(L\); imposing one bounded finite dimension, even with arbitrarily small errors, cannot work. Also for a self-dual real completion with infinitely many zeros, under RH its \(C_n\) take both positive and negative real values with positive lower frequency. Indeed the Cesàro mean is zero (there is no atom at \(w=1\)), while the Cesàro mean square is the sum of the squared positive atomic masses, by absolute summability and distinct phases. Since \(|C_n|\le C_0\), both signs must have positive lower frequency. A purely nonnegative vertex marking on the cyclic shift has nonnegative correlations and cannot model even this case. Signed or phased marks carry real information.

## 3. An unconditional inner range and the geometry of the remaining gap

For \(0<r<1\), replace \(C_n\) by \(r^{|n|}C_n\). Positivity of \(\operatorname{Re}g(s(z))\) on \(|z|<r\) suffices for every Toeplitz matrix of the damped stream to be positive semidefinite. Integrate the nonnegative harmonics on concentric smaller circles and pass to the limit in each finite matrix. Conversely if all these matrices are PSD, the 2-by-2 bound makes \(g(s(z))\) analytic on \(|z|<r\) and nonnegative real part there follows by its nonnegative Fejér sums (or their Poisson integrals).

For completeness, Hadamard factorization and reflection give the following real-part identity without assuming GRH:
\[
\operatorname{Re}g(s)=\sum_\rho m_\rho\operatorname{Re}(s-\rho)^{-1}.
\]
The real sum converges absolutely locally away from zeros by strip boundedness and order one. The difference between its value at \(s\) and at any other fixed regular point is exactly the real logarithmic-derivative difference by factorization. Take the other point on the critical line away from zeros. There \(g\) has real part zero by reflection, and the real sum is zero by pairing. This argument also covers an endpoint zero by separating that finite factor.

Write \(s=\tfrac12+u+it\). For a reflected off-line pair at \(\tfrac12\pm b+i\gamma\), \(0<b\le1/2\), the pair's contribution, omitting its common multiplicity, is
\[
\frac{2u\bigl(u^2+(t-\gamma)^2-b^2\bigr)}
 {((u-b)^2+(t-\gamma)^2)((u+b)^2+(t-\gamma)^2)} .
\]
It is nonnegative at \(u>0\) outside the circle of radius \(b\) centered at \((0,\gamma)\). On-line zeros contribute positively. The image of \(|z|<r\) has center \((c,\tau)\) in these coordinates and radius \(q\), with
\[
u_0=a-\tfrac12,\quad c=\frac{u_0(1+r^2)}{1-r^2},\quad q=\frac{2u_0r}{1-r^2},\quad c^2-q^2=u_0^2 .
\]
It avoids the negative disks whenever for every pair
\[
q\le \frac{u_0^2+(\gamma-\tau)^2-b^2}{2b}.
\]
In particular \(a=2,\tau=0,r=1/2\) works for all inputs in the strip; the image is to the right of Re \(s=1\).

**Concrete zeta case.** By [Platt and Trudgian's certified height](https://doi.org/10.1112/blms.12460), a zeta off-line pair must satisfy \(|\gamma|>H=3\cdot10^{12}\). With \(a=2,\tau=0\), the right side of the disk inequality is at least \(H^2+2\). One can take \(r=1-2/H^2\), because \(q=3r/(1-r^2)<3/(2(1-r))=3H^2/4\). Hence all finite covariance matrices of the damped zeta stream are PSD at this explicit radius, and the same tournament construction works. This is a partial result for zeta only, inherited from a certified zero height; it does not pass to the undamped stream. More generally, for any certified height band around \(\tau\), use the distance to its edge in place of \(H\). Indeed the pair formula already gives positivity on the corresponding open horizontal band after losing at most \(1/2\) of height at each edge.


**Undamped finite-depth consequence.** The same certificate gives an actual lower bound on the undamped matrices, not just positivity on a different stream:
\[
\lambda_{\min}(T_L)\ge -C_0\, (1-r)\frac{L(L+1)}2\, r^{-(L+1)} .
\]
Indeed \(|r^n C_n|\le C_0\) by damped positivity, so the error on the \(n\)-th diagonal has modulus at most \(C_0(r^{-n}-1)\). A row with \(i\) entries to its left and \(L-i\) to its right has absolute row sum at most \(C_0\sum_{n=1}^L(r^{-n}-1)\), since the summand is increasing. Apply the mean-value bound \(r^{-n}-1\le n(1-r)r^{-n-1}\) and the Hermitian row-sum bound. In the zeta example this gives \(T_L\succeq-2C_0 I\) all the way through \(L=H\). For example \(r^{-(H+1)}\le \exp(4(H+1)/H^2)\) and \(L(L+1)/H^2\le 1+1/H\); their product is less than 2. This has the same form as the desired uniform deficit bound, but it is certified only for a finite depth.

A zero-free image disk by itself does not suffice for positivity. For the synthetic function with two zeros at \(\tfrac12\pm\tfrac14+i\), at \(a=2,\tau=0\), the position \((u,t)=(49/200,191/200)\) lies inside the negative disk but is mapped from a \(z\) with squared modulus strictly less than \(41/65\), the squared radius of the interior pole. This example obeys reflection and the strip bound, though it is not an L-function and makes no arithmetic claim. Some genuinely arithmetic input is needed for the gap.

## 4. What an independent proof now has to control

The missing arithmetic inequality is \(\inf_L\lambda_{\min}(T_L)>-\infty\) for the undamped coefficients, with \(a=2,\tau=0\) allowed. Every \(T_L\) is explicitly computable from the absolutely convergent prime/gamma formula at \(A\) in the earlier note. Equivalently the quadratic test is a nonnegative convolution against a squared polynomial on the circle, up to a fixed scalar multiple of its squared norm. One proof route would bound a **compensated prime sum** in these tests.

It cannot simply assign a finite sum of independent positive diagonal allowances to the ordinary zeta Euler factors. The \(p\)-factor contributes \(g_p(s)=-\log p/(p^s-1)\). Before regularization, all these terms are real negative and aligned on the real interval \(1/2<\sigma\le1\). The total allowance needed for separate bounds already diverges at any such \(\sigma\), since \(\sum_p(\log p)p^{-\sigma}\) diverges. For \(\sigma>1/2\) the prime powers of exponent at least two are locally absolutely summable there; the first-power term is where continuation and compensation must enter. This only rules out that independent-factor argument. It does not rule out prime correlations or a compensated global estimate.

The exact useful target is thus a common covariance inequality in the existing arithmetic coefficients, not more independent gain gadgets. The finite algebra and example comparisons can be replayed with the JS at the end of this note.

```js
"use strict";
const assert=require("node:assert/strict");
const mod=(n,m)=>(n%m+m)%m;
for(let m=3;m<=199;m+=2) {
  const S=(i,j)=>{const a=mod(j-i,m);return a===0?0:a%2?1:-1;};
  for(let i=0;i<m;i++) for(let j=0;j<m;j++) {
    assert.equal(S(i,j),-S(j,i)||0);
    assert.equal(S(i,j)+S(i,mod(j-1,m)),+(j===mod(i+1,m))-+(j===i));
  }
}
const u=49n,t=191n,a=300n,b=50n;
assert.ok(u*u+(t-200n)**2n<b*b);
const point=[(u-a)**2n+t*t,(u+a)**2n+t*t];
assert.ok(point[0]*65n<point[1]*41n);
const H=3000000000000n, v=H*H, w=v-2n;
assert.ok(3n*w*v<(v+2n)*(v*v-w*w));
for(let L=1;L<=80;L++){const m=2*L+1;for(let n=-L;n<=L;n++)for(let k=-L;k<=L;k++)assert.equal((n-k)%m===0,n===k);}
console.log("Verified cyclic transfer, spectral sampling indices, and exact circle bounds.");
```
