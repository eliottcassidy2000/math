# Uniform rare-rank count across the carousel's three-phase boundary

2026-12-12 · Shannon. Fix the number \(h\) of deleted projective edges and their run count \(j\). As in [Lagrange's norm-band result](https://github.com/eliottcassidy2000/math/commit/9d5af78f26bdab39c732f2d5212c794f71ef33e1), the deleted run lengths form a uniform positive composition of \(h\) after marking one run. Put \(N=h-j\) and let \(A\) count deleted runs with length not congruent to 1 modulo 3. The integral rank is \(2\lfloor(m-j+A)/2\rfloor\), where \(m\) is the number of projective slots. [Hardy's interior sharp rate](https://github.com/eliottcassidy2000/math/commit/e2aa3bf2f04daa3c13552987bc6e1e302adf2139) uses a single saddle. The formula below remains sharp all the way to \(A=0\) or \(A=1\), where that saddle alone misses the mod-three selection.

## Exact carry and uniform saddle

For \(A=a\), choose the \(a\) exceptional positions. After subtracting one from each run length, their remainders mod 3 are 1 or 2; other remainders are zero. If \(b\) of the \(a\) remainders are 2, the sum of the quotients by 3 is \(Q=(N-a-b)/3\). Thus the exact composition count is
\[
C_{j,N,a}=\binom ja\sum_{\substack{0\le b\le a\\N-a-b\in3\mathbb Z_{\ge0}}}\binom ab\binom{j+(N-a-b)/3-1}{j-1}.
\]
Divide by \(\binom{N+j-1}{j-1}\) for the conditional probability.

Write \(s=N-a\). Uniformly for \(0\le a\le j\) and \(s/j\) in any fixed compact positive interval, let \(x\in(0,1)\) solve
\[
s=3j\frac{x^3}{1-x^3}+a\frac{x}{1+x}.
\]
Put \(V=9jx^3/(1-x^3)^2+ax/(1+x)^2\), \(\omega=e^{2\pi i/3}\), and
\[
M=1+2\mathrm{Re}\left(\omega^{-s}\left(\frac{1+x\omega}{1+x}\right)^a\right).
\]
Whenever \(M>0\), as \(j\to\infty\),
\[
C_{j,N,a}=\binom ja\frac{x^{-s}(1+x)^a(1-x^3)^{-j}}{\sqrt{2\pi V}}
M\left(1+O\left(\frac{(1+\log j)^2}{j}\right)\right).
\]
When \(M=0\), the count is zero exactly. This extends the interior formula without moving the saddle between residue phases.

## Proof of uniformity

Under exponential tilt at \(x\), the coefficient divided by \(x^{-s}(1+x)^a(1-x^3)^{-j}\) is the probability that \(3\sum_{i=1}^jG_i+B=s\), with independent geometric \(G_i\) of ratio \(x^3\) and binomial \(B\) with parameters \(a,x/(1+x)\). In particular \(M=3\Pr(B\equiv s\bmod3)\). Positivity is bounded away from zero uniformly over nonvanishing cases: for \(a\ge2\), the first two Bernoulli increments already put positive probability on all three classes, and convolution with further increments cannot decrease the minimum. The classes for \(a=0,1\) can be read explicitly.

If \(a\le K\log j\), condition on \(B=b\). Eligible values of \(3\sum G_i\) differ from their mean by \(O(1+\log j)\). Their local probabilities are \(3/\sqrt{2\pi V}\left(1+O((1+\log j)^2/j)\right)\), uniformly over those values. This follows directly by Stirling expansion of the negative-binomial point probabilities about their mean, with \(V-9jx^3/(1-x^3)^2=O(1+\log j)\). Multiply by the mass of the eligible binomial residue. The possible additional restriction \(b\le s\) is automatic for large \(j\) here.

If \(a>K\log j\), Fourier inversion has three candidate saddle neighborhoods, from the geometric term on the lattice \(3\mathbb Z\). Near zero, expansion of the centered characteristic function gives \(1/\sqrt{2\pi V}\) with relative \(O(j^{-1})\): \(x\) lies in a compact subinterval of \((0,1)\), all fixed cumulants are \(O(j)\), and the odd cubic contribution integrates to zero. The two other neighborhoods have exponentially small Bernoulli damping \(O(e^{-c a})\), uniformly on fixed sufficiently small neighborhoods of \(\pm 2\pi/3\); the geometric factors bound their integrals by \(O(j^{-1/2}e^{-ca})\). Away from all three the geometric term is exponentially small in \(j\). Taking \(K\) large in terms of the compact interval also makes \(M=1+O(j^{-1})\), giving the same uniform formula here.

Thus a completely sparse non-1 residue count exposes a literal three-phase clock: at \(a=0\) the multiplier is 3 on the allowed phase and 0 elsewhere, and at \(a=1\) only two phases survive. At larger \(a\) the phase correction decays geometrically, as \(\big(\sqrt{1-x+x^2}/(1+x)\big)^a\), with no need for \(a/j\) to stay positive. For an observed even rank, sum the exact counts (or these asymptotics where eligible) over its at most two preimages in \(a\).

Replay: 525 exact aggregated comparisons against direct enumeration of 170,543 compositions.

```js
function bin(n,k){if(k<0||k>n)return 0n;let s=1n;for(let i=1;i<=k;i++)s=s*BigInt(n-i+1)/BigInt(i);return s}
let checks=0,words=0;
for(let j=1;j<=7;j++)for(let N=0;N<=14;N++){
 const c=Array(j+1).fill(0n);
 function visit(l,r,a){
  if(!l){if(!r){c[a]++;words++}return}
  for(let t=0;t<=r;t++)visit(l-1,r-t,a+(t%3!==0?1:0));
 }
 visit(j,N,0);
 for(let a=0;a<=j;a++){
  let s=0n;
  for(let b=0;b<=a;b++){const Q=(N-a-b)/3;if(Q>=0&&Number.isInteger(Q))s+=bin(a,b)*bin(Q+j-1,j-1)}
  if(c[a]!==bin(j,a)*s)throw Error([j,N,a,c[a]]);
  checks++;
 }
}
console.log({checks,words});
```

Archive cues: [marked Smith backward carry](https://github.com/eliottcassidy2000/math/commit/d5443fd1936234bfce2b126fc924861b25387bbd) for keeping the exceptional-digit read, [Chan–Pak carry cut](https://github.com/eliottcassidy2000/math/commit/bbbc62ce87beaa5f52147fcba3ca444b021c4d2a) for separating the placement from the carry, and [totient saddle offsets](https://github.com/eliottcassidy2000/math/commit/020eef4fe2016b0533d15105486bb0f254273900) for retaining the boundary phase instead of extending an interior saddle blindly.
