# Biased maximum-pulse extinction has a dyadic boundary law

This extends [Hardy's finite zero-run theorem](https://github.com/eliottcassidy2000/math/commit/94e05094ca195b329ffd76f6068e3bc49b7c7fb2). In a run of \(n\) zeros bounded by ones, replace each zero independently by 2 with probability \(p\). Until extinction, the row of surviving maximum marks is the rectangular binary difference map \(D^t\), \(D=I+S\), where \(S\) shifts by a site. Let \(\tau\) be its first all-zero row and let \(Z=n-\tau\). This is a model of marks *after* contraction, not an assumption on prime gaps or a proof of Gilbreath.

## A logarithmic recursion at dyadic run lengths

Write \(Q(n,t,p)=\Pr(\tau\le t)\) and \(a=p^2+(1-p)^2,\ p_*=2p(1-p)\). For \(n=2m\) a power of two:
\[
Q(n,t,p)=
\begin{cases}
a^m Q(m,t,p^2/a),&0\le t\le m,\\
Q(m,t-m,p_*),&m\le t\le n.
\end{cases}
\]
Use boundary values \(Q(n,0,p)=(1-p)^n\) and \(Q(n,n,p)=1\). At \(t=m\) either branch gives \(a^m\).

For \(t\ge m\), \(D^m=I+S^m\) first takes the XOR of independently paired bits from the two halves; then the remaining \(t-m\) differences act on that shorter run. For \(t\le m\), \(D^t v=0\) implies \(D^m v=0\), so the two halves are equal. Conditional on that equality, the first half is independent with mark density \(p^2/a\). Conversely, if this half passes its length-\(m\) test, its \(t\)-step recurrence can continue periodically with period \(m\). For \(t>0\), this follows by extending the recurrence both ways from the first \(t\) bits (leading and trailing coefficients are 1), then using \(D^m=I+S^m\) to get the period. The case \(t=0\) just means all marks were zero.

When \(k\ge1\) and \(s\) is the least power of two \(\ge k\), repeated XOR folding on dyadic \(n\ge s\) gives the exact formula
\[
 \Pr(Z\ge k)=Q\left(s,s-k,\frac{1-(1-2p)^{n/s}}2\right).
\]
In particular, for fixed \(0<p<1\), this differs from \(2^{-k}\) by at most \((s/2)|1-2p|^{n/s}\). Couple each compressed bit to a fair bit to get the bound. Thus each fixed late-depth deficit has the same limiting tail as in the fair model along powers of two.

## Just above a power of two the bias survives

Let \(P=2^m\), \(n=P+c\), with fixed integer \(c\). Fix \(k\ge1\), and write \(\eta=1-2p\). For positive \(c\) and \(1\le k\le c\), the identity is exact at every \(P\ge c\):
\[
 \Pr(Z\ge k)=Q(c,c-k,p_*).
\]
Indeed \(D^P=I+S^P\) leaves exactly \(c\) disjoint XOR pairs. For \(k>c\ge0\), the limiting answer is instead
\[
 \lim_{m\to\infty}\Pr(Z\ge k)=a^c 2^{-(k-c)}.
\]
For fixed \(c<0\) the limit is \(2^{-k}\) at all \(k\ge1\). For example, the very last step detects two endpoints when \(n=P+1\): the survival deficit satisfies \(\Pr(Z\ge1)=a\), exactly, compared with limiting \(1/2\) along powers of two. At \(p=1/5\) these are \(0.68\) and \(0.50\). In both cases rank of the one-row read is one.

### Fourier proof and exact error

Orthogonality on the \(k\) output bits gives
\[
 Q(n,n-k,p)=2^{-k}\sum_{\deg A<k}\eta^{\,\mathrm{wt}((1+X)^{n-k} A(X))},
\]
where \(A\in\mathbb F_2[X]\), and weight counts nonzero coefficients. Choose a power of two \(s\ge k-c,\ s>c\), with \(P\ge s\). For \(k>c\), put \(H=(1+X)^{s+c-k}A\), so \(\deg H\le s+c-1\). The polynomial in the weight is
\[
 H(1+X^s+\cdots+X^{P-s}).
\]
If \(0\le c<k\), the characters that do not fill a nonzero interior block are exactly those with \(H=(1+X^s)G,\ \deg G<c\). They give just \((1+X^P)G\), of weight \(2\mathrm{wt}(G)\). Their total contribution after division by \(2^k\) is \(2^{-k}(1+\eta^2)^c\). To see that every \(G\) of degree \(<c\) occurs, take \(A=(1+X)^{k-c}G\). If \(c<0\), the only exception is \(A=0\), as \(\deg H<s\). Every other summand has weight at least \(P/s-1\), since each interior block is the same nonzero residue of \(H\) modulo \(1+X^s\). The absolute error in either limit is therefore at most \(|\eta|^{P/s-1}\).

The distinction is between bulk characters with growing support and endpoint characters with bounded support, not between successful and failed rank checks. It gives a test for biased random surrogates that would be lost by imposing a single fair-bit law at all scales.

## Three archive draws

- [The Gaussian-moment master equation](https://github.com/eliottcassidy2000/math/commit/c462b0648af4bc8a1e3a20d1452b637b3328afb8) used coefficient extraction to isolate the controlling series; here the coefficients of \((1+X)^t A\) identify exactly which characters see only endpoints.
- [The Heisenberg and Gauss-sum investigation](https://github.com/eliottcassidy2000/math/commit/5da54c5f2b8fa91855385a1c3b5fb8c3e525a346) suggested switching to characters rather than trying to count integer paths directly. No identification of Pascal dynamics with that tournament model is needed.
- [The Fano/Hamming/Golay weight-enumerator exploration](https://github.com/eliottcassidy2000/math/commit/eaad1ba816c75d9b7e173a196e0fb7edc8f614e8) suggested retaining dual weights instead of just code dimension. The seam here has a literal weight enumerator \((1+\eta^2)^c\).

Numerical replay: 990 parameter cases comparing the recursion and the boundary estimates with direct Fourier sums.

```js
function Q(n,t,p){
 if(t===0)return (1-p)**n;
 if(t===n)return 1;
 const m=n/2, a=p*p+(1-p)*(1-p);
 return t<=m ? a**m*Q(m,t,p*p/a):Q(m,t-m,2*p*(1-p));
}
function wt(x){let n=0;while(x){x&=x-1n;n++;}return n;}
function power(t){let z=1n;for(let j=0;j<t;j++)z^=z<<1n;return z;}
function walsh(n,t,p){
 const k=n-t, poly=power(t), eta=1-2*p;let a=0;
 for(let A=0;A<2**k;A++){
  let z=0n;for(let j=0;j<k;j++)if(A&(1<<j))z^=poly<<BigInt(j);
  a+=eta**wt(z);
 }
 return a/2**k;
}
let cases=0;
for(const n of [1,2,4,8,16])for(let t=0;t<=n;t++)for(let p of [1/3,1/5,3/4]){
 if(Math.abs(Q(n,t,p)-walsh(n,t,p))>1e-12)throw Error('dyadic');
 cases++;
}
for(const p of [1/5,1/3,3/4])for(let m=5;m<=10;m++)for(let c=-3;c<=3;c++)for(let k=1;k<=7;k++){
 const P=2**m,n=P+c,eta=1-2*p,a=(1+eta*eta)/2,obs=walsh(n,n-k,p);
 if(c>0&&k<=c){
  if(Math.abs(obs-walsh(c,c-k,2*p*(1-p)))>1e-12)throw Error('exact edge');
 }else{
  let s=1;while(s<=c||s<k-c)s*=2;
  let target=c>=0?a**c*2**(c-k):2**(-k);
  if(Math.abs(obs-target)>Math.abs(eta)**(P/s-1)+1e-12)throw Error('crossover');
 }
 cases++;
}
return cases;
```
