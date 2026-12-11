# Resolving adjacent Möbius atoms on the Cayley clock

[Kaczynski's single-atom Airy front](https://github.com/eliottcassidy2000/math/commit/d933a3d7eacb0af7d747e7f90fcb048d0d949d50) identifies the time of each integer. Three further statements separate two distinct tasks: resolving a prescribed local bank, and controlling the full signed read. The local bank is invertible at the critical scale, and future atoms have a uniform rapidly decaying tail there. Earlier integers need a different bound; this does not prove RH or GRH.

Write \(m_A(k)=[z^k]\exp[-A(1-z)/(1+z)]\) with \(A=a\log n\). These are the alternating Laguerre coefficients with the prefactor \(e^{-A}\) retained. The arithmetic amplitude is \(\mu(n)\chi(n)/\sqrt n\).

## 1. Exact discrete observability

Define a tridiagonal operation on sequences indexed by k≥0:
\[
 (Tv)_k=(k+1)v_{k+1}+2k v_k+(k-1)v_{k-1},
\]
with negative-index entries zero. Differentiating the generating function gives \((1+z)^2M_A'(z)=2A M_A(z)\), so \(T m_A=2A m_A\) exactly.

Given a bank \(v=\sum_{j=0}^{J-1}b_jm_{A_j}\) with distinct \(A_j\), the readings \((T^r v)_{k_0}\), \(0\le r<J\), are a Vandermonde matrix in the eigenvalues \(2A_j\), multiplied by the diagonal \(m_{A_j}(k_0)\). Whenever those entries are nonzero, the readings recover all b's. At \(k_0=0\) they are always nonzero because \(m_A(0)=e^{-A}\); only the first J coefficients are needed there. At any interior \(k_0\) the exact method uses at most \(2J-1\) contiguous samples. That stencil is an exact algebraic statement, not a claim that its condition number stays bounded at large A.

## 2. The first critical adjacent scale and stable local marks

The normalized parameter is \(\lambda=a^{2/3}/(n(\log n)^{1/3})\). The centers in k are \(a\log(n+j)/2\), so adjacent centers first have separation comparable to intrinsic front width when \(a\asymp n^{3/2}\sqrt{\log n}\), not at a scale involving n alone.

For \(A\to\infty\) set \(y=(k-A/2)/A^{1/3}\). Uniformly on bounded y,
\[
 A^{1/3}m_A(k)\longrightarrow F(y)=2\operatorname{Ai}(-2y).
\]
This follows directly from the substitution \(z=e^{-u/A^{1/3}}\) in the inversion integral, with \(\Re u>0\). The centered exponent \(A[u/(2A^{1/3})-\tanh(u/(2A^{1/3}))]\) tends to \(u^3/24\). On the period \(|\Im u|\le\pi A^{1/3}\), the real-part difference from the zero-frequency exponent gives a uniform Gaussian bound \(C\exp(-c|\Im u|^2)\), using the same elementary angular estimate as in §3 below. This proof uses only A, so it covers growing n without importing a fixed-n error constant.

Fix J and let \(\lambda\to\lambda_0>0\). In the reference coordinate \(k=a\log n/2+(a\log n)^{1/3}y+O(1)\), normalized column j tends to \(F(y-\lambda_0 j/2)\). The common differential operator \(D_y^2+8y\) has these columns as eigenfunctions with distinct eigenvalues \(4\lambda_0 j\). At any \(y_0<0\) all columns are strictly positive. The jet determinant, on applying the first J powers of the common differential operator at \(y_0\), is exactly
\[
 (4\lambda_0)^{J(J-1)/2}
 \prod_{i<j}(j-i)\prod_{j=0}^{J-1}F(y_0-\lambda_0 j/2).
\]
In particular no relation can hold on any open interval. Hence in any fixed open interval of rescaled y there exist J distinct point samples with invertible limiting matrix: otherwise all evaluation vectors there span a proper subspace, giving a forbidden relation. Round those rescaled positions to the k lattice; the matrix of normalized samples converges to that fixed invertible matrix. This yields a stable finite-bank read at every fixed positive critical \(\lambda_0\), rather than relying on closely spaced numerical differences. The necessary caveat is that the result conditions on other atoms being absent, known, or bounded; it cannot remove the earlier atoms automatically.

## 3. A uniform bound for the future tail

For \(A\ge1\) and \(0\le k\le A/2\), put \(d=A/2-k\). Then
\[
 |m_A(k)|\le C A^{-1/3}\exp(-c d^{3/2}/\sqrt A).
 \tag{1}
\]
Indeed on the circle of radius \(e^{-z}\) with \(0<z\le2\), the real part of \((1-re^{i\theta})/(1+re^{i\theta})\) exceeds \(\tanh(z/2)\) by at least \(c z(1-\cos\theta)\). This follows by subtracting the denominators in the exact expression \((1-r^2)/(1+2r\cos\theta+r^2)\). Thus Cauchy's coefficient integral is bounded by \(C(1+Az)^{-1/2}\exp[kz-A\tanh(z/2)]\). Since \(\tanh(z/2)\ge z/2-z^3/24\), take \(z=\sqrt{8d/A}\) if \(d\ge A^{1/3}\); it is at most two, and the exponent is at most a negative constant times \(d^{3/2}/\sqrt A\). The prefactor is \(O(A^{-1/3})\) in that range. For smaller d take \(z=A^{-1/3}\), which gives the same order with a harmless constant. This proves (1).

In the critical window of §2, uniformly on compact y and compact positive ranges of \(\lambda\), once J exceeds a fixed constant depending on those ranges,
\[
 \limsup_{n\to\infty} (a\log n)^{1/3}\sqrt n\,
 \sum_{j\ge J}\frac{|m_{a\log(n+j)}(k)|}{\sqrt{n+j}}
 \le C e^{-c J^{3/2}}.
\]
For \(J\le j\le n\), \(\log(1+j/n)\ge j/(2n)\), so the distance to the later front is \(\gg aj/n\) after absorbing the bounded y, and (1) gives the stated summable exponential in \(j^{3/2}\). For \(2n<n+j\le n^2\), the distance is \(\gg a\) and the exponent is \(\gg a/\sqrt{\log n}\asymp n^{3/2}\), which beats the number of terms. For \(n+j>n^2\), the distance is a fixed fraction of \(a\log(n+j)\), so the summands are bounded by a factor \((n+j)^{-c a}\). The same proof applies with \(|\mu(n+j)\chi(n+j)|\le1\). The estimate is deliberately one-sided in atom order; on the earlier side the Airy profile oscillates instead of having this exponential suppression.

## Exact check of the discrete operator

With \(p_k=k!e^A m_A(k)\), the recurrence is \(p_{k+1}=(2A-2k)p_k-k(k-1)p_{k-1}\). The replay independently expands \(\exp(2Az/(1+z))\) and compares 2,400 integer-coefficient values.

```js
const C=(n,k)=>{if(k<0||k>n)return 0n;let z=1n;for(let i=1;i<=k;i++)z=z*BigInt(n-i+1)/BigInt(i);return z;};
const fact=[1n];for(let k=1;k<=60;k++)fact.push(fact.at(-1)*BigInt(k));
let checks=0;
for(let A=1;A<=40;A++){
 const B=2n*BigInt(A),p=[1n,B];
 for(let k=1;k<60;k++)p.push((B-2n*BigInt(k))*p[k]-BigInt(k*(k-1))*p[k-1]);
 for(let k=1;k<=60;k++){
  let z=0n;for(let j=1;j<=k;j++){const t=(B**BigInt(j))*(fact[k]/fact[j])*C(k-1,j-1);z+=(k-j)%2?-t:t;}if(z!==p[k])throw Error([A,k]);checks++;
 }
}

console.log({checks});
```
