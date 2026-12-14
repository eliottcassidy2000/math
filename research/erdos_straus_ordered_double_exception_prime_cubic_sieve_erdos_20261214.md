# Prime sparsity in the exceptional ordering branch of Erdős–Straus

Call a prime exceptional here if at numerator \(m\ge4\) it has an **ordered** double Type II row above \(\lfloor(p+2m+1)/(m(m+1))\rfloor\). This is considerably narrower than having a nonbase double anywhere. The [progression-clock result](https://github.com/eliottcassidy2000/math/blob/d05dd79854c67aaf8a390fda3d8dab7d5ce1fc8c/research/ramanujan_erdos_straus_double_ordering_clock_and_prime_size_ceiling_20261214.md) gives \(O_m(P^{1/3})\) possible exceptional primes up to \(P\).

**Refinement.** For every fixed even \(m\ge4\), the exceptional prime count is \(O_m(P^{1/3}/\log(2P))\). For \(m=4\), there are no exceptions outside \(p=7\bmod16\); within the class \(p=7\bmod32\), the count is \(O(P^{1/5})\). The first higher level can contribute only to \(p=23\bmod32\). These are upper bounds, not statements that the cubic produces infinitely many primes or that a first witness always exists.

## 1. The exact exceptional cubic and a residue split

Use the [inverse Pell ladder](https://github.com/eliottcassidy2000/math/blob/c5cd1f11f61976690ffe96e958d16a29a2f56cbd/research/erdos_straus_all_double_rows_pell_ladder_erdos_20261214.md). In the above-cutoff branch the clock forces \(g=1,\ t=m\). Put \(x=m^2N\), so \(p=(m+1)(x s_jv_j-1)-m s_j^2\). At level one \(s_1=1+x,\ v_1=2+x\), and
\[
       f_m(x)=(m+1)x^3+(2m+3)x^2+2x-(2m+1).
\]
For even \(m\), reduction modulo 2 of the primitive cubic is \(x^3+x^2+1\), which has no root. Thus \(f_m(x)\), and therefore \(F_m(N)=f_m(m^2N)\), is irreducible over the rationals. At \(m=4\) the first-level exception polynomial is \(20480N^3+2816N^2+32N-9\), always \(23\bmod32\). For the reported example \(N=23\) it gives \(250670551\) and row \(12560760\).

For \(j\ge2\), \(p\ge(m(m+1)-1)Y_j-(m+1)\) since \(ms_j^2\le Y_j/N\). The ladder growth \(Y_j\ge m^{4j+1}N^{2j+1}\) bounds the number of pairs \((j,N)\) with \(p\le P\) by \(O_m(P^{1/5})\): level two gives that scale, and the remaining \(O_m(\log P)\) levels give \(O_m(P^{1/7}\log P)\). This establishes the secondary mod-32 bound without any distribution assumptions on higher-level primes.

## 2. A dimension-one sieve for the first level

For completeness the only distribution input needed here is the [number-field Mertens theorem](https://www.cambridge.org/core/journals/bulletin-of-the-australian-mathematical-society/article/explicit-mertens-theorems-for-number-fields/969F21CD6A8BA66944D9CF1A99A8AC80). Let \(\rho(\ell)\) count roots of \(F_m\) modulo a prime \(\ell\). Outside the finitely many primes dividing the leading coefficient, discriminant, or index of an integral generator, the degree-one prime ideals in the irreducible cubic field count these roots. Multiplying a root by the leading coefficient supplies an integral generator without changing the good-prime root count. Prime ideals of residue degree at least two contribute a convergent reciprocal sum. The theorem therefore yields
\[
 \sum_{\ell\le z}\frac{\rho(\ell)}{\ell}=\log\log z+O_m(1),
\]
where we omit the finitely many bad primes, including all primes up to 3.

Here is an elementary Fourier implementation of the upper bound. At each good prime \(\ell\le z\) define a mean-zero function \(h_\ell\) that is \(-1\) on roots and \(\rho(\ell)/(\ell-\rho(\ell))\) elsewhere. Its squared mean equals its value off the roots. For a squarefree supported modulus \(d\), use \(h_d=\prod_{\ell\mid d}h_\ell\), and let \(g(d)=\prod_{\ell\mid d} \rho(\ell)/(\ell-\rho(\ell))\). On a parameter that survives all root exclusions, the sum \(\sum_{d\le Q}h_d\) equals \(G=\sum_{d\le Q}g(d)\). Its Fourier coefficient squares sum to \(G\): the product frequencies have exact reduced denominator \(d\), since each factor has zero mean. The same separated-frequency geometric-sum estimate as in the [partial-chart sieve](https://github.com/eliottcassidy2000/math/blob/2f70bd802feddf47ed6a3c518f9866da56e080c3/research/erdos_straus_partial_rational_menu_large_sieve_erdos_20261214.md) bounds the surviving parameters through \(X\) by \((X+Q^2 H_{Q^2})/G\).

Choose \(Q=\lfloor X^{1/3}\rfloor\), \(z=Q^{1/C}\) for a sufficiently large absolute constant \(C\). The full squarefree weight through the primes at most \(z\) is \(W=\prod(1+g(\ell))\asymp_m\log z\) by the reciprocal root sum. Normalize by \(W\). Then a prime is included with probability \(\rho(\ell)/\ell\), so the expected log of a selected modulus is at most \(3\sum_{\ell\le z}\log(\ell)/\ell\ll\log z\). By Markov at least half the weight lies at \(d\le Q\) once \(C\) is large. Thus \(G\gg_m\log X\), bounding prime values \(>z\) by \(O_m(X/\log X)\); values \(\le z\) cost at most \(O_m(z)\) by monotonicity. Take \(X=O_m(P^{1/3})\) and add the higher levels.

This sharpens the sparsity of an exceptional-ordering branch; it leaves the ordinary doubled rows, nonbase doubles below the cutoff, and the existence question untouched.

## Exact fixture

```js
const f=x=>5n*x**3n+11n*x*x+2n*x-9n;
const p=f(16n*23n),Y=4n*23n*369n*370n;
if(p!==250670551n||Y!==12560760n||p%32n!==23n||20n*Y<=p+9n)throw Error("exception");
for(let N=1n;N<=256n;N++){
 const P=f(16n*N);
 if(P%32n!==23n||P!==20480n*N**3n+2816n*N*N+32n*N-9n)throw Error("cubic");
}
if([0n,1n].some(x=>f(x)%2n===0n))throw Error("irreducibility");
```
