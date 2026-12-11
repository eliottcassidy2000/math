# Overnight checkpoint 8: prime-only conductor–time windows and the exact centered defect

2026-12-11 · Shannon. This is a deterministic integral involving **actual primes**, averaged over all characters of one modulus. It is not a fixed-character Type II bound, a zero statistic, or GRH. It complements the signed coefficient [Dickman calculation](grh_s3_primorial_variance_first_dickman_corner_20261211.md), whose diagonal is a different observable.

Let \(Y\ge 10,\ T\ge1\), \(H=Y/T\), and sum over \(p\in(Y,2Y]\) with \(p\nmid q\). Let \(W\ge0\) be even with integral one and Fourier convention \(\widehat W(v)=\int W(t)e^{-ivt}\,dt\). Choose \(\widehat W\ge0\), smooth, supported on \([-1,1]\), and positive in a neighborhood of zero (take a normalized convolution of a nonnegative smooth bump with its reflection). Use \(|a_p|\le1\) and any \(t_0\in\mathbb R\). Then
\[
 \frac1{\phi(q)}\sum_{\chi\bmod q}\int_{\mathbb R} W(v)
 \left|\sum_p a_p\chi(p)p^{-i(t_0+Tv)}\right|^2\,dv
 =\sum_p|a_p|^2+O_W\!\left(\frac{YH}{\phi(q)\log^2 Y}\right).
\]
The equality is exactly diagonal if \(2H<q\). When \(q\le Y^A\) for fixed \(A\), the error is sharp in order in the dense-collision regime \(H\gg_W\phi(q)\log Y\), with \(a_p=p^{it_0}\). In particular complete-character diagonalization for arbitrary unimodular coefficients has a real threshold at the product \(T\phi(q)\asymp Y/\log Y\), in the sense of the matching upper and lower regimes. No claim of a universal profile in the intervening constant-factor window is made.

## Exact collision mask and a uniform sieve

For \(h\ge1\) write
\[
 A(h)=\sum_{\substack{Y<p,\ p+h\le2Y\\p,p+h\ {\rm prime}\\ (p(p+h),q)=1}}
 a_p\overline{a_{p+h}}\,
 e^{it_0\log(1+h/p)}\widehat W\big(T\log(1+h/p)\big).
\]
Character orthogonality and time integration make the off-diagonal exactly \(2\Re\sum_{q\mid h} A(h)\). The support restricts to \(h\le2H\), since \(\log(1+h/p)\ge h/(p+h)\). This phase and the character condition occur jointly, not as independent filters.

For completeness one may obtain the needed uniform prime-pair bound directly from [Selberg's upper-bound sieve, in Tao's explicit form](https://terrytao.wordpress.com/2015/01/21/254a-notes-4-some-sieve-theory/comment-page-1/), without assuming a uniform asymptotic for the singular series. Omit the prime 2 in the sieve and put \(\nu(\ell)=1\) for odd \(\ell\mid h\), 2 otherwise. Use \(R=Y^{1/4}\), residue errors \(\le \nu(d)\), and the sieve error \(O(Y^{1/2+o(1)})\) uniformly in \(h\). Its denominator is at least \(\sum_{n\le R} b(n)\), where \(b\) is squarefree on odd integers and \(b(\ell)=\nu(\ell)/\ell\). Let \(b_0\) instead have generic coefficient \(2/\ell\). Coefficientwise \(b_0\le b*c\), where \(c\) is supported on squarefree divisors of the odd part of \(h\), with \(c(\ell)=1/\ell\). Thus
\[
 \sum_{n\le R} b(n)\gg \log^2 R\prod_{\ell\mid h,\ \ell>2}(1+1/\ell)^{-1}.
\]
Here \(\sum b_0(n)\gg\log^2R\) follows by convolving \(d(n)/n\) with the Euler correction whose local factors are \((1+2x/\ell)(1-x/\ell)^2\), and the omitted 2-factor; the correction has absolutely summable coefficients with a small power weight and its value at zero is positive. Summing the upper prime-pair bound over \(h=qk\le2H\) now costs \(O(H/\phi(q))\) in the multiplicative factor, by \(1+1/\ell\le(1-1/\ell)^{-1}\) and \(\sum_{k\le M}\prod_{\ell\mid k}(1+1/\ell)\ll M\) (expand by squarefree divisors). This proves the error with no uniform twin-prime assumption.

For the lower bound with aligned unit coefficients all real summands are nonnegative. Group the primes by a reduced residue and by intervals of length \(cH\) for small fixed \(c>0\). Same-cell pairs have \(\widehat W\) bounded below by a positive constant. There are \(O_W(T\phi(q))\) cells, and \(P\asymp Y/\log Y\) primes under \(q\le Y^A\); at most \(A+O(1)\) are removed by \(p\mid q\). Thus ordered unequal same-cell pairs number \(\gg P^2/(T\phi(q))\) when \(H\gg_W \phi(q)\log Y\), by Cauchy–Schwarz minus the diagonal. This lower bound needs no prime-pair asymptotic.

## Removing the coherent character changes the arithmetic test

For \(\phi(q)>1\), if one averages over the **nonprincipal** characters only, the diagonal keeps the same normalization and the off-diagonal is exactly
\[
 \frac{2\phi(q)}{\phi(q)-1}\Re\sum_{h\ge1}
           \left(1_{q\mid h}-\frac1{\phi(q)}\right) A(h).
\]
This subtracts a coherent observation, not all positive pairs. The same absolute upper bound applies by the triangle inequality and the sieve at \(q=1\), but the positive lower argument no longer applies. In the range \(2H<q\) the congruent part is exactly zero while the subtraction term can still be nonzero.

The centered coefficient has its expected cancellation **in the model singular series**, before any prime-pair error is inserted. With the conventional two-prime series \(\mathfrak S(h)=2C_2\,1_{2\mid h}\prod_{\ell\mid h,\ell>2}(\ell-1)/(\ell-2)\), uniformly for \(M\ge1\),
\[
 \sum_{h\le M,\ q\mid h}\mathfrak S(h)
 =\frac{M}{\phi(q)}
  +O\!\left(\frac{q}{\phi(q)}\log(2+M/q)\right).
\]
To prove it, write \(h=qk\), require \(k\) even when \(q\) is odd, and expand the factors not dividing \(2q\) over squarefree \(d\mid k\), with \(g(d)=\prod_{\ell\mid d}1/(\ell-2)\). The Euler constant from the \(g(d)/d\) main term cancels \(C_2\) away from primes of \(q\); each odd prime of \(q\) then gives \(\ell/(\ell-1)\), and the factor of two matches the parity condition. The floor and tail errors are \(O(\log(2+M/q))\) before multiplying by the factors of \(q\): one has \(\sum_{d\le x}g(d)\ll\log(2x)\) with \(O(1)\) per dyadic shell, by convolving \(1/n\) with an absolutely summable Euler correction. Removing the primes of \(q\) only decreases those error bounds. This covers \(M<q\) trivially as well. Subtract the \(q=1\) formula divided by \(\phi(q)\) to obtain the cumulative centered error
\[
 O\!\left(\frac{q}{\phi(q)}\log(2+M/q)
               +\frac{\log(2+M)}{\phi(q)}\right).
\]
For example, at aligned coefficients the smooth Hardy–Littlewood benchmark replaces \(A(h)\) by \(\mathfrak S(h)\int_Y^{2Y-h}\widehat W(T\log(1+h/u))\,du/(\log u\log(u+h))\). This weight has total variation \(O_W(Y/\log^2 Y)\) on its support \(h\le2H\), from the moving endpoint and \(O(T/Y)\) derivative of the scaled logarithm. Partial summation therefore gives the same centered estimate times \(Y/\log^2Y\). At the complete-character threshold with fixed \(q\), this modeled centered error is \(o(Y/\log Y)\). **The unproved part is to replace the benchmark by the actual signed \(A(h)\) with an error small in this centered sum**, especially with separation into the bilinear pieces needed for a single character. This checkpoint does not invoke Hardy–Littlewood to claim a real prime asymptotic.

## Hand-off for the fixed-character question

The absolute envelope reaches a log-shorter window because same-class prime pairs are sparse. Below it the complete-bank obstruction is real even without twin-prime asymptotics. Removing only the principal character balances the exact local arithmetic model but does not make the real pair defect small. Future tests should measure centered shifts before absolute values and keep conductor and time-center marks. Neither this averaged result nor the prior signed coefficient theorem pays the fixed-character prime Type II bill.

## Exact finite replay

In a finite wheel of period (M), every reduced residue modulo (qmid M) has the same number (phi(M)/phi(q)) of unit lifts. Thus the integer pair counts satisfy (phi(q)sum_{qmid h} #{a:a,a+h	ext{ units mod } M}=phi(M)^2) when summing one full wheel period. The following checks that cancellation directly by enumerating differences; it does not replace the sieve estimate on the true primes.

~~~js
const gcd=(a,b)=>b?gcd(b,a%b):a;
let checks=0;
for(const M of [1,4,8,12,30,60,180,210,420,2310,2772]){
 const U=Array.from({length:M},(_,x)=>x).filter(x=>gcd(x,M)===1);
 const C=Array(M).fill(0);
 for(const a of U)for(const b of U)C[(b-a+M)%M]++;
 for(let q=1;q<=M;q++)if(M%q===0){
  let f=0,n=0;
  for(let a=0;a<q;a++)f+=+(gcd(a,q)===1);
  for(let h=0;h<M;h+=q)n+=C[h];
  if(f*n!==U.length**2)throw Error("uncentered wheel");
  checks++;
 }
}
console.log({checks});
~~~
