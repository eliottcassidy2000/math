# Erdős #25: Sparse-core repertoires allow genuinely crossing residues

**PROVED, arbitrary phases on a restricted modulus class.** Fix an integer \(r\ge0\) and a repertoire \(\mathcal D\subseteq\mathbb N\) with
\[
    \sum_{d\in\mathcal D}\frac{(\log(2d))^r}{d}<\infty.
\]
Suppose each selected physical modulus admits some factorization \(m=d v\) with \(d\in\mathcal D\) and at most \(r\) distinct primes occurring to *exponent exactly one* in \(v\). The two factors need not be coprime. With one arbitrary residue per distinct modulus and arbitrary finite activation thresholds \(T_m\ge m\), the activated union has natural density equal to the Haar width of the unactivated union. Neither core cylinders nor remaining prime factors have to be disjoint or laminar. In particular the number of exponent-one primes in \(m\) can grow without bound.

This is an extension of the published [squarefull-kernel truncation argument](https://erdosproblems.ai/wiki/research/erdos_25/squarefull_kernel_truncation), which already proves the assertion with bounded exponent-one rank in \(m\) itself and therefore covers \(\ell^a p\). The new input is an **external repertoire** of sparse cores, which can carry arbitrarily many exponent-one primes and can cross one another. The [reused-coordinate stopping proof](erdos25_laminar_reused_crt_tokens_erdos_20261211.md) is a different argument for nested-or-disjoint cores. This result does not prove unrestricted [Erdős #25](https://conjectures.io/problems/erdos25-erdos-25).

## Absorb the squarefull part into the repertoire

Write \(v=s t\), with \(s\) its squarefull part and \(t\) squarefree of rank at most \(r\). Squarefull integers are counted by \(O(\sqrt{Y})\) up to \(Y\), using the representation \(s=a^2 b^3\) with \(b\) squarefree. They have finite reciprocal log moments of every fixed degree. Thus the set
\[
   \mathcal C=\{ds:d\in\mathcal D,\ s\text{ squarefull}\}
\]
also has \(\sum_{c\in\mathcal C}(\log(2c))^r/c<\infty\), by enlarging the positive sum to all pairs and using
\((\log(2ds))^r\ll_r (\log(2d))^r+(\log(2s))^r\).
Choose one representation \(m=c t\) per physical modulus. If \(\mathcal C\) satisfies the same log moment, the proof below needs only that representation, with no uniqueness beyond one row at each physical modulus.

For \(\mathcal T_r\), the squarefree integers with at most \(r\) primes, familiar Mertens/Chebyshev estimates give
\[
 R_r(X)=\sum_{\substack{t\le X\\t\in\mathcal T_r}}1/t
   \ll_r (\log\log(3X))^r.
\]
We also use the [near-ceiling almost-prime bound](https://erdosproblems.ai/wiki/research/erdos_25/squarefull_kernel_truncation) from that argument: for \(X^{1/2}\le Y<X\) and \(r\ge1\),
\[
 \sum_{\substack{Y<t\le X\\t\in\mathcal T_r}}1/t
 \ll_r(\log\log(3X))^{r-1}
       \left(\frac1{\log X}+\frac{\log(X/Y)}{\log Y}\right).
\]
For completeness, \(\sum_{t\le X,t\in\mathcal T_r}\log t\le\sum_{u\le X,u\in\mathcal T_{r-1}}\vartheta(X/u)\ll X R_{r-1}(X)\). Split at \(\sqrt X\) to bound the counting function, then partial-sum over \((Y,X]\). For \(r=0\) this interval contains no eligible \(t\) for large \(X\).

## Localized counting after one cutoff-dependent lift

Let \(U\) be the full Haar union, and \(W\) any fixed periodic guard of period \(K\). For an upper bound work with nominal activation \(n\ge m\), earlier than any actual threshold. Set
\[
 M=\lfloor\sqrt{\log X}\rfloor,\qquad
 L=\operatorname{lcm}\bigl(K,\{c\in\mathcal C:c\le M\}\bigr),\qquad
 \eta=(\log X)^{-1}.
\]
No comparison assumption on the small cores is needed: \(\log L\le\log K+M\log M\).

*Large cores.* A nominally activated class modulo \(m\) hits at most \(X/m\) integers up to \(X\). So all rows with \(c>M\) cost at most
\[
  X R_r(X)\sum_{c>M}1/c=o(X).
\]
Indeed the tail of the log reciprocal moment tends to zero, while \(\log(2M)\asymp\log\log X\). Enlarging the sum to all pairs \((c,t)\) is safe for distinct physical moduli.

*Small cores.* Replace each row with \(c\le M\) by its residue classes modulo \(D=\operatorname{lcm}(L,m)=L u\). Crucially \(u=m/\gcd(L,m)\) divides \(t\), since \(c\mid L\). It need not equal \(t/\gcd(t,L)\) when \(c,t\) share primes. Activate the refined rows at \(D\). In each fiber \(n=b+Lk\) with \(0\le b<L\), this is exactly \(k\ge u\) in a specified residue modulo \(u\), where \(\Omega(u)\le r\). The [bounded-rank finite counting estimate](https://erdosproblems.ai/wiki/research/erdos_25/bounded_prime_rank) gives at most \(2^r(X/L)\) times the conditional Haar union width in that fiber. It allows multiple residues per quotient modulus. Summing over the fibers in \(W\) gives at most \(2^r X\mu(U\cap W)\).

*Extra delay.* The only nominal hits lost in the lift have \(m\le n<D\le L t\). Except for the at most \(\eta X\) integers with \(n\le\eta X\), this requires \(t>Y=\eta X/L\). Their number is at most
\[
 X\left(\sum_{c\in\mathcal C}1/c\right)
       \sum_{\substack{Y<t\le X\\t\in\mathcal T_r}}1/t=o(X),
\]
because \(\log(X/Y)=O_K(\sqrt{\log X}\log\log X)\). This is the reason a lift that can be vastly larger than the arriving modulus still costs only \(o(X)\) overall. We never charge a single crossing modulus as if it were already activated.

Combining the estimates gives \(\overline d(B\cap W)\le2^r\mu(U\cap W)\) for the actual union \(B\). Take \(W\) to be the complement of any finite unactivated prefix, whose delayed version differs only on a finite set. This proves that the upper-density approximation error tends to zero as the prefix Haar widths exhaust \(\mu(U)\). Finite prefixes also give the converse lower bound. It follows that \(d(B)=\mu(U)\), and partial summation gives the same logarithmic density.

## A truly crossing, nonsummable example

Let \(p_i\) denote the \(i\)-th prime, and take \(d_n=\prod_{j=n}^{2n}p_{2j}\). Its log reciprocal moments are finite (Bertrand's bound gives \(\log d_n=O(n^2)\) and \(d_n\ge2^{n+1}\)). Choose disjoint finite banks of odd-index primes with reciprocal sum at least \(d_n\) in bank \(n\), and use all \(d_n p\) for primes \(p\) from that bank. Odd-index prime reciprocals diverge, since their difference from the even-index sum is bounded by a telescoping tail estimate. Thus \(\sum 1/(d_n p)\) diverges, while the exponent-one rank of these moduli is unbounded. If the core residues are zero, the core cylinders for \(n\in[N,2N]\) all cross pairwise (they meet and the moduli are incomparable), so arbitrarily large such sets cannot be partitioned into a bounded number of laminar lanes. The theorem permits arbitrary other residues as well.

**Boundary.** Mere summability of the core repertoire does not justify the multiplication by \(R_r(X)\) at the chosen cutoff. Unbounded rank in the *remaining* squarefree factor is also not covered.

## Exact arithmetic replay

Use small repertoires with crossings and shared prime factors in \(c,t\). Directly enumerate fibers and early lost hits to check the correction \(u=m/\gcd(L,m)\) and the near-ceiling delay condition. The asymptotic bound itself is analytic.

```js
const g=(a,b)=>b?g(b,a%b):a, l=(a,b)=>a/g(a,b)*b, mod=(a,b)=>(a%b+b)%b;
const cores=[1,2,3,5,6,10,14,15,21,35,77], tails=[1,2,3,5,6,7,10,11,14,15,21,22,33,35,55];
let fiber=0,late=0,overlap=0,tests=0;
for(const M of [5,10,15,30])for(const K of [1,4,7,12]){
 const L=cores.filter(d=>d<=M).reduce(l,K),X=3000,Y=X/(10*L);
 const seen=new Set(), rows=[];
 for(const d of cores)for(const t of tails){
  const q=d*t;if(q>500||seen.has(q))continue;seen.add(q);
  const a=(7*d+3*t+d*t)%q,T=q+(d+t)%q;
  if(d>M)continue;
  const e=g(L,q),u=q/e,D=l(L,q);
  if(D!==L*u||t%u)throw Error("refinement period");
  const C=Array.from({length:L},(_,b)=>{if(mod(a-b,e)!==0)return -1;for(let j=0;j<u;j++)if(mod(L*j-(a-b),q)===0)return j;throw Error("quotient missing");});
  if(g(d,t)>1)overlap++;
  let all=0,settled=0,lost=0;
  for(let n=1;n<=X;n++){
   const b=n%L,j=(n-b)/L;
   const direct=mod(n-a,q)===0,quotient=C[b]>=0&&j%u===C[b];
   if(direct!==quotient||(n>=D)!==(j>=u))throw Error("fiber");
   fiber++;
   if(direct&&n>=T){
    all++;
    if(n>=D)settled++;
    else{lost++;if(n>X/10&&t<=Y)throw Error("missed near-ceiling charge");late++;}
   }
  }
  if(all!==settled+lost)throw Error("cutoff split");
  tests++;
 }
}
console.log({tests,fiber,late,overlap});
```

Output: `tests=852, fiber=2556000, late=24035, overlap=456`.
