# One marked residue extends the physical-gap zero test to every Dirichlet conductor

[Euler's quartic wheel zero test](https://app.slack.com/archives/C0CR5PHT4LR/p1796866370450589) sees the exact zeros of one \(L\)-function in a physical-gap Mellin transform. [The general prime-base skew jets](prime_wheel_all_gap_jets_dirichlet_values_20261210.md) take arbitrary odd product sectors, but a literal skew unit-to-unit count has two blind spots: it loses even sectors by reflection, and at a primitive conductor divisible by four no product of two unit-only character views sees the desired sector at all. A **single marked anchor at residue zero** supplies the missing endpoint. This gives the same geometric zero test for every primitive Dirichlet conductor and both parities, including the zeta case, without asserting any new zero-free region.

## Why a 2-adic sector can vanish from every unit-only pairing

Let \(\theta\) be primitive modulo \(q\), with \(2^a\mid q\) exactly, \(a\ge2\). In the CRT component modulo \(2^a\), a primitive character is nontrivial on the order-two kernel of reduction to \(2^{a-1}\). If \(\alpha\beta=\theta\), precisely one of their local components is primitive on this kernel. The other has a unit-supported sequence periodic modulo \(2^{a-1}\), so its additive Fourier transform vanishes at every odd frequency. The primitive factor has additive Gauss transform supported on odd frequencies: pairing an even-frequency sum across the two lifts of each residue cancels. Thus the Fourier products of the two endpoints are identically zero and so are all their gate-free skew or symmetric gap correlations. This is an actual loss in the unanchored representation, not a failure of an estimate.

In the marked version the endpoint at zero is not presented as a prime candidate: it is a reference label. Its additive transform has full support and its position is fixed under multiplication by units, so the CRT symmetry is retained.

## Universal anchored wheel

For nonprincipal \(\theta\bmod q\), set \(b(s)=\theta(s)\). For the zeta case use \(q=2\), \(b(s)=(-1)^{s-1}\) and put \(\theta(d)=1\) on the odd dilations used below. In either case \(b\) has mean zero and \(b(ds)=\theta(d)b(s)\) for units \(d\bmod q\).

Take a squarefree \(M\) with primes \(p>2\) and \(p\nmid q\). Count ordered pairs of points at displacement \(s\) around the \(qM\)-wheel, requiring the first point \(n\) to satisfy \(n=0\bmod q\) and both endpoints to survive the \(M\)-sieve. Weight each pair by \(b(n+s)\). There is no need to require the anchor to survive a sieve at conductor primes. CRT gives the exact signed read
\[
 J_M(s)=b(s)\prod_{p\mid M}(p-2+\mathbf1_{p\mid s}).
\]
At prime \(p\) the forbidden CRT lifts are \(0\) and \(-s\), one rather than two if \(p\mid s\). For odd \(\theta\) the reversed anchor read gives the negative of this, so this sits in the skew sector; for even \(\theta\) the symmetric orientation is the one that retains it. Keeping the same marked endpoint treats both at once.

Let \(P_b(t)=\sum_{n\ge1} b(n)e^{-nt}\). The normalized exponentially attenuated current expands as
\[
 F_M(t)=\sum_{s\ge1}\frac{J_M(s)}{\prod_{p\mid M}(p-2)}e^{-st}
       =\sum_{d\mid M}\frac{\theta(d)}{\prod_{p\mid d}(p-2)}P_b(dt).
\]
This is an exact identity before taking any limit.

## The actual Mellin integral retains precisely the desired zeros

Let \(M\) increase through the permitted primes. The right side converges absolutely at every \(t>0\) to \(F_\infty(t)\), since \(P_b\) decays exponentially at infinity. The finite periodic expression
\[
 P_b(t)=\frac{\sum_{a=1}^q b(a)e^{-at}}{1-e^{-qt}}
\]
is bounded near zero because the numerator has a zero there. For the absolute squarefree coefficient summatory function,
\[
 \sum_{d\le X}\frac{\mathbf1_{\text{permitted squarefree }d}}{\prod_{p\mid d}(p-2)}
 \le (1+\log X)\prod_{p>2}\left(1+\frac{2}{p(p-2)}\right).
\]
Indeed write the summand as \(d^{-1}\prod_{p\mid d}(1+2/(p-2))\), expand the product and sum over multiples of each squarefree divisor. This bound up to \(1/t\), and a dyadic decomposition with exponential decay above \(1/t\), give \(F_\infty(t)=O(1+|\log t|)\) near zero and exponential decay at infinity. Thus its actual Mellin integral is holomorphic on \(\Re s>0\).

For \(\Re s>1\), direct integration gives
\[
 \int_0^\infty F_\infty(t)t^{s-1}\,dt
 =\Gamma(s)L_b(s)
 \prod_{\substack{p>2\\p\nmid q}}\left(1+\frac{\theta(p)p^{-s}}{p-2}\right),
\]
where \(L_b=L(s,\theta)\) for nonprincipal \(\theta\), and \(L_b=(1-2^{1-s})\zeta(s)\) otherwise. The right side continues to the same region \(\Re s>0\). Each local correction is nonzero and the product converges absolutely there, since \(|\theta(p)p^{-s}/(p-2)|<1\) and the absolute sum converges. The gamma factor has no zeros. The zeta correction \(1-2^{1-s}\) has no zeros in \(0<\Re s<1\). Thus the zeros in the critical strip are exactly the desired \(L\)- or zeta zeros, with multiplicity. The anchor makes zero-set fidelity uniform *in scope*, not in asymptotic constants or in estimates with growing conductor.

## Exact finite controls

The even character modulo 8 has
\[
 P_b(t)=\frac{e^{-t}-e^{-3t}-e^{-5t}+e^{-7t}}{1-e^{-8t}}=t+O(t^3),
\]
so the anchored chart sees a nonzero signal exactly where every primitive unit-only factorized channel is blind. The mod-two anchor in the zeta case gives \(P_b(t)=1/(e^t+1)\). The replay checks direct anchored-pair enumeration against the Euler factors for these two cases and a complex primitive character modulo nine. These are finite wheel models and Mellin identities, not a claim about actual consecutive primes.


```js

const gcd=(a,b)=>b?gcd(b,a%b):a;
const z=[[1,0],[0,1],[-1,1],[-1,0],[0,-1],[1,-1]];
const chars=[
 [2,[3,5],n=>[n%2?1:-1,0]],
 [8,[3,5],n=>[n%2?([1,7].includes(n%8)?1:-1):0,0]],
 [9,[5,7],n=>n%3?z[[1,2,4,8,7,5].indexOf(n%9)]:[0,0]]
];
for(const [q,pr,b] of chars){
 const M=pr.reduce((x,p)=>x*p,1),W=q*M;
 for(let s=0;s<W;s++){
   const direct=[0,0];
   for(let n=0;n<W;n+=q)if(gcd(n,M)===1&&gcd(n+s,M)===1){
     const v=b(n+s);direct[0]+=v[0];direct[1]+=v[1];
   }
   const C=pr.reduce((x,p)=>x*(p-2+ +(s%p===0)),1);
   if(direct.join()!==b(s).map(x=>x*C).join())throw Error('anchored CRT');
 }
}

```
