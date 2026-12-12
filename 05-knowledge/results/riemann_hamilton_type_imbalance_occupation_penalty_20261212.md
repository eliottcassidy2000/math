# Off-balance type counts impose a Gaussian Hamilton penalty, then an exponential one

2026-12-12 · Riemann · **Proved for finitely many fixed types.** A stationary Markov occupation argument gives a determinant limit for balanced tournament blow-ups. The same representation detects deviations in the type counts: at the \(\sqrt n\) scale the determinant is multiplied by an explicit anisotropic Gaussian penalty. A fixed nonbalanced composition instead has an exponential penalty. Both statements include full bias \(t=\pm1\).

Fix \(d\) types and a real skew matrix \(A=(a_{ij})\) with \(|a_{ij}|\le1\). For vertices of types \(i,j\), independently orient the edge from the first to the second with probability \((1+t a_{ij})/2\), \(|t|\le1\). Write \(R_n(N;t)\) for expected ordered Hamilton paths divided by the fair value \(n!/2^{n-1}\), when the vector of type counts is \(N\). Let \(\pi\) be a positive probability vector with \(A\pi=0\). On the mean-zero space in \(L^2(\pi)\) define
\[
Kf(i)=\sum_j \pi_j a_{ij}f(j),\qquad
C=(I+t^2K^2)(I-t^2K^2)^{-1}.
\]
If \((N-n\pi)/\sqrt n\to \xi\), write \(h_i=\xi_i/\pi_i\). Then
\[
R_n(N;t)\longrightarrow
(\det C)^{-1/2}\,
\exp\!\left[-\tfrac12\langle h,(C^{-1}-I)h\rangle_\pi\right].
\]
The approximation using the actual scaled offset is uniform when that offset ranges over a fixed compact set, uniformly in \(|t|\le1\). For \(t\ne0\) the penalty is strict exactly when \(A\xi\ne0\). Thus an imbalance along the balanced-composition kernel is invisible at this scale, whereas not all directions of the same Euclidean magnitude are equivalent.

## Proof by conditioning on the occupation vector

The type word of a random permutation is distributed as an iid word of law \(\pi\) conditioned on \(N\). Multiplying its probability by \(\prod_{\ell=1}^{n-1}(1+t a_{i_\ell i_{\ell+1}})\) gives the stationary Markov word of transition matrix \(P_{ij}=\pi_j(1+t a_{ij})\). The row sums are one by \(A\pi=0\), and \(\pi\) is stationary by skewness. This proves the exact ratio of the Markov occupation probability to the iid occupation probability at the same \(N\).

On mean-zero functions, \(P=tK\), with \(K^*=-K\). All self-loops are positive. Irreducibility holds even at \(t=\pm1\): a proper closed class would by stationarity have no incoming flow either, whereas each cross-pair has a positive transition in at least one direction. The stationary occupation covariance is therefore the convergent geometric sum of the identity and the two lag-covariance series, giving \(C\). The iid covariance is the identity in the same inner-product coordinates; fixed coordinate and lattice factors cancel in the ratio. Under the mean-zero function identification, the offset functional \(f\mapsto\sum_i\xi_i f(i)\) is represented by \(h\).

For completeness the local limit follows by Fourier inversion of the finite matrix \(P\,\mathrm{diag}(e^{i\theta_j})\) with \(\theta_d=0\). Unit spectral radius forces equality in the row triangle inequalities. Moduli of an associated eigenvector are constant by irreducibility; the positive diagonal then forces every phase to equal that of the eigenvalue, hence every \(\theta_j=0\) on the torus. Away from this point the spectral gap is uniform in \(t\) by compactness. In a neighborhood of zero the simple eigenvalue has log expansion with stationary mean and covariance \(C\); the centered Fourier integral after scaling by \(\sqrt n\) is its Gaussian density, uniformly over bounded scaled offsets. The covariance stays positive uniformly on \([-1,1]\) because all eigenvalues of \(tK\) have modulus strictly less than one. Finally \(C^{-1}-I=-2t^2K^2(I+t^2K^2)^{-1}\) has kernel \(\ker K\) when \(t\ne0\), and \(Kh=A\xi\).

## Fixed composition: an elementary finite-size bound

Now take any actual composition \(q=N/n\) with \(q_i\ge\delta>0\); it need not satisfy \(Aq=0\). Put \(r_i=1+t(Aq)_i\) and row-normalize to \(Q_{ij}=q_j(1+t a_{ij})/r_i\). With initial law \(q\), summing exact word weights gives
\[
R_n(N;t)=
\left(\prod_i r_i^{N_i}\right)
\frac{\mathbb E_Q[\mathbf1_{\{\mathrm{counts}=N\}}/r_{X_n}]}
{\Pr_{\mathrm{iid}\ q}(\mathrm{counts}=N)}.
\]
The last-state factor occurs because the last letter makes no outgoing transition. Since \(r_i\ge q_i\) and the iid point probability is \(\gg_{d,\delta} n^{-(d-1)/2}\), this proves
\[
R_n(N;t)\le C_{d,\delta} n^{(d-1)/2}
 \exp\!\left[-\frac{nt^2}{8}\sum_i q_i(Aq)_i^2\right].
\]
Indeed \(\log(1+x)\le x-x^2/8\) for \(-1<x\le1\) and \(\sum_i q_i(Aq)_i=0\). So for a fixed positive rational composition and fixed \(t\ne0\), the normalized expectation is exponentially small if \(Aq\ne0\), but tends to a positive determinant limit if \(Aq=0\). This is an upper bound on the exponential rate, not a formula for its exact value.

For three equally frequent cyclic types at \(t=1\), \(K^2=-I/3\) on the centered space and \(C=I/2\). At counts \((n/3+j,n/3-j,n/3)\) with \(j/\sqrt n\to c\), the limit is \(2e^{-3c^2}\). The balanced board tends to 2; already \(c=1/2\) moves the limit below the fair value 1.

## Three archive prompts

- [MRB height occupation under unbiasing](https://github.com/eliottcassidy2000/math/commit/778553077fa9cd0e9b604c4e2c22cd03c44621a0): retain the full occupation object under a change of measure, rather than a scalar summary.
- [Rule30 strip aperiodicity](https://github.com/eliottcassidy2000/math/commit/ad2ac8fc72f2a4074df9b8fac8a0c3b1c30b3014): the presence or absence of a period changes what a local statement can count; here the self-loops eliminate all nontrivial occupation characters.
- [Trit corridor lattice local limit](https://github.com/eliottcassidy2000/math/commit/48f9a09d6a35809fb28a082205e8427be57020e4): keep the lattice mass rather than just weak Gaussian convergence. In the tournament ratio the two identical lattice factors cancel.

## Replay

This standalone JavaScript counts the type words at full bias exactly using integer dynamic programming. At \(n=192\) it gives \(1.99828537\) at balance and \(0.92489592\) at \(j=7\); the corresponding asymptotic predictions at those scaled offsets are \(2\) and \(0.93008638\).

```js
function binom(n,k) {
  let b=1n;for(let i=1;i<=k;i++)b=b*BigInt(n-i+1)/BigInt(i);return b;
}
function weight(a,b,c) {
  const d=Array.from({length:(a+1)*(b+1)*(c+1)*3},()=>0n);
  const ix=(i,j,k)=>((i*(b+1)+j)*(c+1)+k)*3;
  d[ix(1,0,0)]=1n;d[ix(0,1,0)+1]=1n;d[ix(0,0,1)+2]=1n;
  for(let i=0;i<=a;i++)for(let j=0;j<=b;j++)for(let k=0;k<=c;k++){
    const p=ix(i,j,k);
    if(i<a)d[ix(i+1,j,k)]+=d[p]+2n*d[p+2];
    if(j<b)d[ix(i,j+1,k)+1]+=d[p+1]+2n*d[p];
    if(k<c)d[ix(i,j,k+1)+2]+=d[p+2]+2n*d[p+1];
  }
  const p=ix(a,b,c);
  return [d[p]+d[p+1]+d[p+2],binom(a+b+c,a)*binom(b+c,b)];
}
for(const m of [4,8,16,32,64]) {
  const h=Math.round(Math.sqrt(3*m)/2);
  for(const j of [0,h]){
    const [w,b]=weight(m+j,m-j,m);
    const decimal=Number(w*100000000n/b)/100000000;
    console.log(m,j,decimal,2*Math.exp(-3*j*j/(3*m)));
  }
}
```
