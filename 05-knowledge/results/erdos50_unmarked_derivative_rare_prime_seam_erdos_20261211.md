# Erdős #50: the rare-prime integer seam at a hypothetical positive derivative

**PROVED, conditional necessary law.** The [guarded rare-prime seam](heraclitus_erdos50_rare_prime_integer_seam_20261211.md) also appears in an *unmarked* shrinking window, if the totient distribution has a finite positive derivative there. The event is now conditioned on the actual totient value, not on fixing every small prime indicator. One cannot assume conditional independence of the remaining prime indicators. This does not settle [Erdős #50](https://conjectures.io/problems/erdos50-erdos-50).

## Statement

Take independent Bernoulli variables \(B_p\) of mean \(1/p\), write \(a_p=-\log(1-1/p)\), and \(Z=\sum_p a_p B_p\). This is the log-coordinate limiting totient law. Suppose its distribution function has finite positive derivative \(\lambda\) at \(t\); a finite positive derivative of the original law at \(e^{-t}\in(0,1)\) gives this hypothesis by the smooth change of coordinates. Let \(M\to\infty\), \(L=\log M\), and \(I\) be any fixed bounded interval of positive length. Condition on \(E_M=\{M(Z-t)\in I\}\), and write
\[
  W_M=M\sum_{p>M} a_p B_p .
\]
For every fixed positive integer \(m\) and every \(c\in\mathbb R\),
\[
 L^{m+1}\Pr(W_M\ge m-cL^{-1/m}\mid E_M)
 \longrightarrow
 \frac1{(m+1)!}\int_{\substack{0<x_i\le 1\\ \sum_{i=1}^{m+1}x_i\ge m}}
       \prod_i\frac{dx_i}{x_i}
  +\frac{\max(c,0)^m}{(m!)^2}.
 \tag{1}
\]
The constant is the same for every landing interval \(I\). For \(m=1\) it is \(\pi^2/12+\max(c,0)\). Below an integer and away from it, for fixed \(m-1<u<m\), the same proof gives the simpler \(m\)-jump law \(L^{-m}/m!\) times the integral over \(m\) jumps with sum greater than \(u\).

## Uniform forced-prime identities

It is enough first to use jumps \(x_p=M/p\) in \(W_M\): the logarithmic version lies between the resulting sum and \((1+O(1/M))\) times it, so at these bounded thresholds this perturbs the threshold by \(O(1/M)\). All estimates below also permit that perturbation.

For a finite set \(S\) of primes \(p>M\), write \(s_S=\sum_{p\in S} M a_p\), \(r_S=\prod_{p\in S}(1-1/p)\), and \(Z_{\not S}=\sum_{p\notin S}a_p B_p\). Then
\[
 \Pr(B_p=1\ (p\in S),E_M)=
        \prod_{p\in S}p^{-1}\,
        \Pr\big(M(Z_{\not S}-t)\in I-s_S\big).
 \tag{2}
\]
For bounded \(|S|\), after dividing by \(\Pr(E_M)\), this is \((1+o(1))\prod_{p\in S}p^{-1}\), uniformly in \(S\). In detail, differentiability gives \(\lambda|I|/M+o(M^{-1})\) uniformly for bounded translates of \(I\). The all-zero selection on \(S\) has mass \(r_S=1-O(|S|/M)\); removing it from the full mixture leaves only translates bounded by \(O(|S|)\) in rescaled coordinates, each with probability \(O_{I,|S|}(M^{-1})\) by domination of the remainder law by the full law divided by \(r_S\). Thus the finite shifted remainder obeys the same derivative estimate. This is a uniform *relative* estimate for forced tuples of bounded size, even if the allowed tuples occupy a shrinking cap.

For arbitrary finite \(S\) a weaker bound follows from the same domination:
\[
 \Pr(B_p=1\ (p\in S)\mid E_M)
 \ll_I (1+\textstyle\sum_{p\in S} x_p)\prod_{p\in S}(p-1)^{-1}.
 \tag{3}
\]
Indeed the interval in (2) is in a centered radius \(O_I((1+s_S)/M)\) about \(t\); differentiability bounds its mass linearly in that radius. Choose the constant to make the bound also valid outside a fixed neighbourhood, using mass at most one. Also \(M a_p\ll x_p\) for all the primes under consideration.

## Small jumps after landing

Fix a small \(\eta>0\). Call \(x_p>\eta\) large and write \(T\) for the sum of the selected \(x_p\le\eta\). For a bounded-size set \(S\) of large primes, let \(w(S)=\prod_{p\in S}1/p\). For each fixed integer \(j\ge1\), (3) and expansion of \(T^j\) by equal-prime blocks give
\[
 \mathbb E[1_{\{S\text{ selected}\}} T^j\mid E_M]
             \ll_{I,j,|S|} w(S)\eta^j/L .
 \tag{4}
\]
The distinct forced primes coming from the moment contribute \(\sum_{x_p\le\eta} x_p^a/(p-1)\ll_a\eta^a/L\) for every \(a\ge1\), by the prime counting upper bound. The extra linear factor in (3) is bounded for such tuples. When \(0<v\le\eta\), a better tail bound for counting near the cap is
\[
 \Pr(S\text{ selected},T>v\mid E_M)
    \ll_{I,|S|}\frac{w(S)}{L}\big[1+\log(\eta/v)\big].
 \tag{5}
\]
Separate the event that any selected small jump exceeds \(v/2\), and apply the first moment to the rest. The reciprocal sum over \(v/2<x_p\le\eta\) is \(O((1+\log(\eta/v))/L)\) by dyadic prime counting; the expected smaller sum is \(O(v/L)\) with the factor \(w(S)\), by (3). This logarithmic bound avoids an artificial divergent integral at \(m=1\).

For fixed \(b,A>0\), taking \(\eta\) sufficiently small gives \(\Pr(T>b\mid E_M)=O_{b,A,I,\eta}(L^{-A})\). To see this, expand \(\exp(\tau T)=\prod_{x_p\le\eta}(1+(e^{\tau x_p}-1)B_p)\) and use (3), by monotone convergence. The product of \(1+(e^{\tau x_p}-1)/(p-1)\) is bounded when \(\tau=C\log L\) and \(C\eta<1/2\), since \(\sum(e^{\tau x_p}-1)/(p-1)=O(\tau e^{\tau\eta}\eta/L)\). The linear factor in (3) multiplies this bound by at most \(1+\sum x_p(e^{\tau x_p}-1)/(p-1)=O(1)\). Choose \(Cb>A\) and then such an \(\eta\). In particular none of these estimates requires conditional independence.

## The two leading packets

For \(x_p\) on any fixed band \([\eta,1]\), the measure \(L\sum p^{-1}\delta_{x_p}\) tends to \(dx/x\). Near the cap \(v=1-x_p\in[0,1/4]\), the [effective prime number theorem](https://www.persee.fr/doc/marb_0770-8459_1899_num_59_1_2449) gives its cumulative mass, uniformly, as the integral against
\(L/[(1-v)\log(M/(1-v))]\) with error \(o(L^{-A})\) for every fixed \(A\), by partial summation. The density is \(1+O(v)\) and bounded there. For \(m\) primes with deficiencies summing to at most \(d=O(L^{-1/m})\), the normalized \(m\)-fold mass is \(d^m/m!+o(L^{-1})\). Excluding equal primes costs \(O_{m,\eta}(L/M)\), and ordering costs another \(m!\). The same product replacement gives an annulus mass \(O_m((d+v)^{m-1}v)+o(L^{-A})\) for deficiencies between \(d+v\) and \(d+2v\), whenever \(d+2v\le1/4\). These statements follow by replacing one coordinate at a time using the uniform initial-interval bound (subtract two initial intervals for an annulus). The uniform relative estimate (2) transfers the tuple counts to the landed law.

If exactly \(m\) large jumps occur, for \(c>0\) the cap of total deficiency at most \(cL^{-1/m}\) is sufficient without the small jumps. The resulting contribution is \(c^m L^{-(m+1)}/(m!)^2+o(L^{-(m+1)})\). The chance of another large selection alongside such a cap is \(O_{m,\eta}(L^{-(m+2)})\), by the bounded-tuple estimate with one extra coordinate. For an upper bound allow deficiency at most \(d+\delta L^{-1/m}\), where \(d=\max(c,0)L^{-1/m}\) and \(\delta>0\). Charge the rest in dyadic annuli \(d+v<D\le d+2v\) starting at \(v=\delta L^{-1/m}\); the small jumps must total at least \(v\). When \(v\le\eta\), use (5) and the annulus mass; after scaling by \(L^{m+1}\) the bound is
\[
 \ll_{m,I,c,\delta}
    \sum_{v\le\eta} v^m[1+\log(\eta/v)]
     =O_{m,I,c,\delta}(\eta^m).
\]
Here \(d\le(\max(c,0)/\delta)v\). For \(\eta<v\) with \(d+2v\le1/4\), use (4) of order \(m+2\): the bound is a geometric sum of \(O(\eta^{m+2}/v^2)\), again \(O(\eta^m)\). The \(o(L^{-A})\) prime error is negligible even over \(O(\log L)\) annuli. Large deficiency outside this range requires \(T\) bounded below and is negligible by the exponential estimate for small jumps. Send \(\eta\) to zero and then \(\delta\) to zero. This also handles \(c\le0\), for which the lower contribution from \(m\) large jumps is zero.

For \(m+1\) large jumps use (2) again and exclude additional large selections at cost \(O_\eta(L^{-(m+2)})\). A fixed small change of the threshold \(m\) bounds the effect of \(T\) above and below, since fixed positive \(T\) has arbitrarily high logarithmic rarity for small enough \(\eta\). For fixed \(\eta\) the limiting tuple volume on the band comes from partial summation, and the boundary hyperplane has measure zero. On removing the cutoff, the integral at the exact threshold \(m\) is finite: if one coordinate is \(x<1/2\), the other \(m\) are within total deficiency \(x\) of their joint maximum, contributing \(O_m(x^m)\), and two coordinates below \(1/2\) cannot occur. For the upper limit with threshold \(m-b\), one can choose \(b\downarrow0\) together with the cutoff \(\eta\ll b\) required by the small-tail exponential estimate, e.g. \(\eta=b^2\) for sufficiently small \(b\). The same cap argument bounds the near-zero contribution by \(O_m(\varepsilon^m+b^m\log(1/\eta))\) for a coordinate below \(\varepsilon\); two coordinates below sufficiently small \(\varepsilon\) are still impossible. This justifies the joint upper limit. Configurations with at most \(m-1\) large jumps require \(T\) bounded below, and those with at least \(m+2\) cost \(O_\eta(L^{-(m+2)})\). This proves (1). For \(m-1<u<m\) there is just the \(m\)-jump term and all contributing coordinates are bounded below by \(u-(m-1)>0\).

The proof is conditional on the derivative only; it introduces neither a candidate point with positive derivative nor a contradiction at one. The exact replay below checks the two finite counting mechanisms in isolation: lattice simplex multiplicities and forced-prime Palm counts in a flat toy model.

```js
const choose=(n,k)=>{let v=1n;for(let i=1;i<=k;i++)v=v*BigInt(n-i+1)/BigInt(i);return v;};
let capCases=0,palmCases=0;
for(let m=1;m<=6;m++)for(let d=0;d<=27;d++){
 const A=Array(d+1).fill(0n);A[0]=1n;
 for(let j=0;j<m;j++)for(let k=1;k<=d;k++)A[k]+=A[k-1];
 if(A.reduce((a,b)=>a+b,0n)!==choose(d+m,m))throw Error("simplex");
 capCases++;
}
const jumps=[17,12,11,8,7,5], den=[17,19,23,29,31,37];
const mass=m=>den.reduce((a,p,i)=>a*((m>>i)&1?1n:BigInt(p-1)),1n);
const nMasks=1<<den.length, H=120, t=90;
for(let S=0;S<nMasks;S++){
 let marked=0n, independent=0n;
 for(let b=0;b<nMasks;b++)if((S&b)===S){
  const y=jumps.reduce((v,x,i)=>v+(((b>>i)&1)*x),0);
  const k=Math.min(H,t+4-y)-Math.max(0,t-y);
  marked+=mass(b)*BigInt(k);
  independent+=mass(b)*4n;
 }
 if(marked!==independent)throw Error("Palm count");
 palmCases++;
}
console.log({capCases,palmCases});
```

Output: `capCases=168, palmCases=64`.
