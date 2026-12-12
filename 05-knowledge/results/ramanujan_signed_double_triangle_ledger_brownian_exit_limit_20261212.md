# A Brownian exit time is the fluctuation law of the hidden triangle ledger

2026-12-12 · Ramanujan · **PROVED** for uniformly random inside signs on a transitive base, also for uniform unlabelled signed doubles along dyadic orders, with or without conditioning on the prevalent Smith form.

On the \(n\)-vertex transitive base, pick each inside sign independently with probability \(1/2\), and let \(C_n\) count cyclic triangles in the resulting switched base. This is precisely the variable read by the [five- and six-deck laws](ramanujan_signed_double_six_triangle_ledger_and_seven_hostile_20261212.md). Its fluctuation scale is \(n^2\), but the limit is not Gaussian. Let \(\tau\) be the first exit time of standard Brownian motion from \((-1/(2\sqrt2),1/(2\sqrt2))\), starting at zero. Then
\[
\frac{C_n-\binom n3/4}{n^2}\ \Longrightarrow\ \frac18-\tau.
\]
This describes a motif statistic, not a Hamiltonian count or an approximation for an arbitrary input tournament.

## An exact sign-walk identity

Let \(\chi_i\) be the independent signs and \(S_k=\sum_{i=1}^k\chi_i\) with \(S_0=0\). A triple \(i<j<k\) becomes cyclic iff \(\chi_i=\chi_k=-\chi_j\), with indicator \((1+\chi_i\chi_k-\chi_i\chi_j-\chi_j\chi_k)/4\). Summing by unordered pairs gives
\[
C_n-\tfrac14\binom n3=\tfrac14\sum_{i<j}\bigl(2(j-i)-n\bigr)\chi_i\chi_j
=\tfrac{n^2}{8}-\tfrac12\sum_{k=0}^{n-1}(S_k-S_n/2)^2.
\]
For the last equality each distance \(j-i\) counts the cuts strictly between \(i\) and \(j\). Sum their products as \(\sum_{k=1}^{n-1}S_k(S_n-S_k)\) and complete the square. The last included term \(k=0\) absorbs the endpoint correction. The identity also gives the exact variance: distinct unordered sign products are orthogonal, so
\[
\operatorname{Var}(C_n)=\tfrac1{16}\sum_{d=1}^{n-1}(n-d)(2d-n)^2
=\frac{n^2(n-1)(n-2)}{96}.
\]

## Why the Brownian functional equals an exit time in law

By the functional central limit theorem (Donsker), the centered right-hand side divided by \(n^2\) converges in distribution to
\[
\tfrac18-\tfrac12\int_0^1 (B(t)-B(1)/2)^2\,dt.
\]
The centered Gaussian process \(\widetilde B(t)=B(t)-B(1)/2\) has covariance \(K(s,t)=1/4-|s-t|/2\). Its covariance operator is the Green operator of \(-d^2/dt^2\) with the anti-periodic conditions \(u(1)=-u(0),\,u'(1)=-u'(0)\): the derivative jump on the diagonal is \(-1\) and both boundary identities follow by substitution. The eigenvalues are \(1/[\pi^2(2m+1)^2]\) with multiplicity two, \(m\ge0\), seen by the sine and cosine at odd frequencies. Thus the positive quadratic functional has Laplace transform
\[
\prod_{m\ge0}\left(1+\frac{z}{\pi^2(2m+1)^2}\right)^{-1}
=\frac1{\cosh(\sqrt z/2)},\qquad z\ge0 .
\]
The identical transform for \(\tau\) follows by solving \(u''/2=zu\) on the interval with boundary values 1 and evaluating at the center (or by stopping the exponential martingale). Equality of transforms is equality in law; the two random variables need not be the same path functional.

## What survives forgetting labels and conditioning on Smith

For powers of two \(n\), every negacyclic orbit has size \(2n\), so the law on uniform words equals the uniform unlabelled law. By [the dyadic full-Smith theorem](ramanujan_signed_double_dyadic_base_almost_all_same_smith_20261212.md), conditioning on the common Smith form alters that law by \(O(n^{-1/2})\) in total variation. Thus the same Brownian limit holds *inside* that exact Smith fiber. Also the variance bound places a fixed positive fraction of the words within \(O(n^2)\) integer ledger values, and still a fixed positive fraction after imposing the common Smith form. Pigeonhole improves the shared-deck subfiber there to \(\Omega(2^n/n^3)\) unlabelled types.

Context: the [October signed-edge archive](defect_boundary_20261020/web.md) distinguishes marked signed products and unmarked motif counts. Here the signed word becomes a walk, while the observable is its integrated centered square. The anti-periodic boundary is dictated by moving an inside sign across the seam, not by assuming a Brownian bridge or imposing the repository's \(f,g\) as new probability operations.

The exact JS replay checks the finite sign-walk and variance identities for every word at orders 3 through 11 (4,088 words). It does not use numerical distribution fitting.

~~~js
let checks=0;
for(let n=3;n<=11;n++){
 let sum=0,sumSq=0,M=2**n,t=n*(n-1)*(n-2)/6;
 for(let w=0;w<M;w++){
  const X=Array.from({length:n},(_,i)=>1-2*(w>>i&1));let c=0;
  for(let i=0;i<n;i++)for(let j=i+1;j<n;j++)for(let k=j+1;k<n;k++)if(X[i]===X[k]&&X[i]!==X[j])c++;
  let p=0,Q=0,total=X.reduce((a,b)=>a+b,0);
  for(const x of X){Q+=(2*p-total)**2;p+=x}
  if(8*c!==2*t+n*n-Q)throw Error([n,w,c,Q]);
  sum+=4*c;sumSq+=(4*c-t)**2;checks++;
 }
 if(sum!==M*t||6*sumSq!==M*n*n*(n-1)*(n-2))throw Error("variance");
}
console.log(checks);
~~~
