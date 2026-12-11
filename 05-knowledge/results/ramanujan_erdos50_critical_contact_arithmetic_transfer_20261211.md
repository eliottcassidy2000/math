# The critical late-prime theta factor survives on actual integers

Let \(L=\log\log y\), let \(x=x_y\sim\kappa L^2\) for fixed \(\kappa>0\), and choose \(n\) uniformly among \(1,\ldots,N\). Compare
\[
 S_{\rm int}(n)=\sum_{\substack{p>y\\p\mid n}}y\log\frac p{p-1},
 \qquad
 S_{\rm ind}=\sum_{p>y}B_p\,y\log\frac p{p-1},
 \quad B_p\text{ independent Bernoulli}(1/p).
\]
For each fixed \(\eta>0\), it suffices that
\[
       \frac{\log N}{\log y}\ \ge\
       x+(1+\eta)\frac{x\log L}{L}.
       \tag{1}
\]
Then
\[
 \frac{\#\{n\le N:S_{\rm int}(n)>x\}}{N}
       \sim \Pr(S_{\rm ind}>x).
\]
In particular the independent tail's **periodic prefactor**, not just its logarithmic order, transfers. The law of the entire finite prime-divisibility panel \(y<p\le y L^7\), conditioned on exceedance, also transfers in total variation. Even its conditional law at overshoot thresholds \(x+u/t\) transfers for fixed \(u\ge0\), where \(t\) is the independent saddle. This includes the [discrete Gaussian contact count and marked overshoot law](kaczynski_erdos50_critical_tail_prefactor_and_full_simplex_marks_20261211.md). This is a late-tail arithmetic comparison, **not** a comparison for the complete totient distribution or its local derivative in Erdős #50.

The leading constant in the logarithmic sample-size threshold is sharp: \(\liminf \log N/(L^2\log y)>\kappa\) implies (1) eventually, while \(\limsup \log N/(L^2\log y)<\kappa\) makes the event impossible. Indeed each jump is at most \(1+O(1/y)\), so an exceeding integer must be divisible by more than \(x/(1+O(1/y))\) distinct primes \(>y\). This necessary bound does not settle the subleading margin in (1).

## Sparse subset inversion rather than a full-period modulus

Let \(\mathcal P=(y,B]\cap\mathbb P\), \(B=yL^7\), and \(\lambda=\sum_{p\in\mathcal P}1/p\ll (\log L)e^{-L}\) by the prime number estimate and partial summation. Write \(Z\subseteq\mathcal P\) for the activated panel. For \(S\subseteq\mathcal P\), the probability that \(S\subseteq Z\) is \(1/\prod_{p\in S}p\) in the independent model. On integers it is \(\lfloor N/\prod_{p\in S}p\rfloor/N\), which is no larger and differs by at most \(1/N\).

Take any \(f:2^{\mathcal P}\to[0,1]\). Its Boolean Möbius expansion is \(f(Z)=\sum_{S\subseteq Z}\Delta f(S)\) with \(|\Delta f(S)|\le2^{|S|}\). Truncate at \(|S|\le K\); this is exact on \(|Z|\le K\). For \(q=|Z|>K\) the absolute remainder is bounded by
\[
 1+\sum_{j\le K}2^j\binom qj\ \le\ (1+3^K)\binom qK.
\]
The last inequality counts a \(j\)-set inside a \(K\)-set. In both models the \(K\)-th factorial-binomial moment is at most \(\lambda^K/K!\), by the inclusion probabilities. Hence the total-variation error for the panel is bounded by
\[
    2(1+3^K)\lambda^K/K!+(CB)^K/N
\]
for an absolute constant \(C\). Unlike an exact CRT panel comparison, the exponent on \(B\) is the maximum permitted subset order rather than the number of primes.

Use the [independent saddle theorem](kaczynski_erdos50_critical_tail_prefactor_and_full_simplex_marks_20261211.md): its initial intensity is \(1/\log y\), its saddle satisfies \(t=L+3\log L+\log\kappa+o(1)\), and its periodic prefactor is bounded above and below at fixed \(\kappa\). In particular
\[
       \log\Pr(S_{\rm ind}>x)=-xL-3x\log L+O(x).
\]
With \(K=\lceil x+(1+\eta/2)x\log L/L\rceil\), Stirling gives
\[
 \log(2(1+3^K)\lambda^K/K!)
   \le -xL-(3+\eta/2)x\log L+x\log\log L+o(x\log L).
\]
Here \(\log K=2\log L+O(1)\); all the \(O(K)\) and \(O((K-x)\log L)\) terms are smaller than \(x\log L\). Thus it is \(o(\Pr(S_{\rm ind}>x))\). The rounding term is smaller still by (1) since \(\log B=\log y+7\log L\). This proves a panel comparison on the actual scale of the rare event, not just \(o(1)\) without a rate.

## Discard the far tail without discarding the phase

Write \(R\) for the part from \(p>B\). Set \(h=L^{-2}\), \(s=A L^5\), where \(A>\kappa+1\) is fixed. Each far jump \(z_p\le2y/p\) has \(sz_p=o(1)\), and
\[
 \log\mathbf E e^{sR}
 \le \sum_{p>B}\frac{e^{s z_p}-1}{p}
 \ll s y/(B\log B)=o(1).
\]
For independent activations use the product bound. For integers expand the finite product into subsets with nonnegative coefficients and dominate each inclusion probability by its independent counterpart; then extend the positive bound to all primes. Markov now gives \(\Pr(R>h)\le e^{-A L^3+o(1)}=o(\Pr(S_{\rm ind}>x))\) in either model.

The independent prefactor theorem also gives \(\Pr(S_{\rm ind}>x\pm h)\sim\Pr(S_{\rm ind}>x)\). Indeed \(t\asymp L\), \(d(M-tx)/dx=-t\), and \(dM/dx\asymp1\) by differentiating the two saddle integrals. Thus a shift \(h=o(1/L)\) leaves both the relative exponential and the continuous, positive periodic factor unchanged to \(1+o(1)\). The same holds around \(x+u/t\) for fixed \(u\).

For an arbitrary panel event \(E\), compare the integer and independent probabilities of \(E\) and exceedance by first omitting the far tail. Except on \(\{R>h\}\), the finite-panel thresholds \(x\) and \(x-h\) sandwich the true threshold (and \(E\) is unchanged). The panel variation error and the independent probability of the width-\(2h\) threshold band are both \(o(\Pr(S_{\rm ind}>x))\), uniformly in \(E\). This proves the relative tail comparison and, after dividing by exceedance probabilities, conditional total variation. Keeping thresholds \(x+u/t\) yields the joint count/overshoot transfer; the process's independent-model limits are not recomputed here.

## Exact finite check

The replay computes both panel distributions over exact integer numerators, then checks the sharper pre-\(\lambda\) form of the total-variation inequality, retaining the true independent \(K\)-th factorial-binomial moment and the exact low-order rounding terms. This is an algebraic replay of the comparison mechanism, not a finite test of the saddle asymptotic.

```js
const ps=[3,5,7,11,13,17],r=ps.length,L=1<<r;
const pop=Array.from({length:L},(_,i)=>i.toString(2).replace(/0/g,"").length),Q=ps.reduce((a,b)=>a*BigInt(b),1n);
function exact(N){
 const M=BigInt(N),cnt=Array(L).fill(0n),w=Array(L).fill(0n),ib=Array(L).fill(0n),ia=Array(L).fill(0n);
 for(let n=1;n<=N;n++){let s=0;for(let j=0;j<r;j++)if(n%ps[j]===0)s|=1<<j;cnt[s]++;}
 for(let s=0;s<L;s++){
  let prod=1n;w[s]=1n;
  for(let j=0;j<r;j++)if(s>>j&1)prod*=BigInt(ps[j]);else w[s]*=BigInt(ps[j]-1);
  ia[s]=M/prod;ib[s]=Q/prod;
 }
 let tv=0n;
 for(let s=0;s<L;s++){let z=cnt[s]*Q-w[s]*M;tv+=z<0n?-z:z;}
 for(let k=1;k<=r;k++){
  let m=0n,round=0n;
  for(let s=0;s<L;s++){
   if(pop[s]===k)m+=ib[s];
   if(pop[s]<=k){let z=ia[s]*Q-ib[s]*M;round+=2n**BigInt(pop[s])*(z<0n?-z:z);}
  }
  if(tv>2n*(round+2n*M*(1n+3n**BigInt(k))*m))throw Error({N,k});
 }
}
for(let N=1;N<=800;N+=7)exact(N);
console.log('690 exact total variation and factorial-budget checks');

```
