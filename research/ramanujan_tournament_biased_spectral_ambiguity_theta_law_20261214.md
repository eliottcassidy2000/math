# A moving theta factor in biased registered-spectral ambiguity

Let A be an n by n binary board with independent Bernoulli(p) entries, for fixed 0<p<1. Read every uniform registered characteristic polynomial as in the [complete fiber classification](https://github.com/eliottcassidy2000/math/blob/a3f6c2cab7bbb15b630561ac4ac1b795e567ab0e/research/ramanujan_tournament_registered_spectrum_complete_binary_fibers_20261214.md). The fair-coin sharp asymptotic was independently established by [Hardy](https://github.com/eliottcassidy2000/math/commit/8ce08fefcae604daaa15ea8787e51b4412b94655). For biased coins the constant is not in general fixed even after selecting the parity of n.

Write v=p(1−p), w=(n−1)p−1/2, and
```
Theta_v(w) = sum_(k in Z) exp(−(k−w)^2/(2v)).
```
Then the probability of a nontrivial fiber is
```
(1+o(1)) · 2n(n−1) v^n (2π n v)^(−n/2)
                 · exp(7/12 + 1/(24v)) · Theta_v(w).
```
Moreover, conditional on ambiguity there is with probability 1−o(1) a unique twin made by swapping an all-zero and an all-one row, or the transpose operation. The two orientations are equally likely. In the row orientation, the conditional distribution of the common column total is, in total variation, the discrete Gaussian on integer s with weights exp(−(s−1−w)^2/(2v)). Thus the center is (n−1)p+1/2, and the width stays bounded rather than growing like sqrt(n).

## Why the regular-block twins are negligible

For a Bernoulli(p) square block of order m, expose the bottom-right square of side m−ceil(m/3). For a prescribed common degree, each row meeting it must fill its remaining left-side sum, and each column meeting it must fill its remaining top-side sum. Those two families use disjoint unexposed cells, and each has m−ceil(m/3) independent binomial checks with point masses O_p(m^(-1/2)). Summing over degrees shows that the probability of a regular block is at most exp(−(2/3)m log m+O_p(m)). A nondegenerate twin has two such independent unchanged square blocks of sizes r,s with r+s=n. Summing over all cuts costs only exp(O(n)), so the total is exp(−(2/3)n log n+O_p(n)), smaller than the claimed main term. This upper bound does not require a precise enumeration of regular bipartite graphs.

By the degenerate part of the fiber theorem, the remaining ambiguity is exactly equal column sums with at least one zero and one full row, or the transposed event. Those events are disjoint, since equal row sums are incompatible with both a zero and a full row. A chosen ordered zero/full pair costs v^n. Its column equality event has probability
```
S = sum_(k=0)^(n−2) Pr(Bin(n−2,p)=k)^n,
```
because all n unexposed column sums must agree. Two distinct ordered pairs either conflict, or prescribe at least three full or empty rows, costing an extra factor at most max(p,1−p)^n. Their remaining binomial norm is at most a constant multiple of S, by the calculation below also for n−3 and n−4 unexposed rows. There are O(n^4) such pair-pairs, so overlaps are negligible. This proves the 2n(n−1) multiplier and the unique-pair conclusion.

## Stirling and the moving lattice

Let m=n−2 and x=k−mp. Uniformly on bounded x, Stirling gives
```
log Pr(Bin(m,p)=k)
 = −(1/2) log(2π m v)
   + [−(x²+(1−2p)x)/(2v) + (1−1/v)/12]/m + O_p(m^(−2)).
```
The ratio of successive binomial masses, (m−k)p/((k+1)(1−p)), also gives a uniform bound by the central mass times exp(−c_p·(k−mp)^2/m+O_p(1/m)); multiplying ratios outward from a mode proves the bound on both sides. Hence raising to n leaves a summable Gaussian envelope in k−mp. Completing the square in the displayed expansion centers it at k=w. Replacing m by n in the power contributes exp(1), and the Stirling term and square completion give the combined factor exp(7/12+1/(24v)). The approximation of the sum, and of its normalized weights in total variation, is uniform over the fractional lattice shift because the bounded-x Stirling remainder and Gaussian envelope are uniform there. The identical argument with m=n−3 or n−4 shows that the ratios needed for overlap bounds stay bounded.

For p=1/2 take the integer or half-integer lattice according to n, giving the theta constants theta_3(0,e^−2) and theta_2(0,e^−2) of [DLMF §20.2](https://dlmf.nist.gov/20.2). More generally this is a theta function evaluated at the moving phase w mod 1. If p is irrational the phases are dense, and the normalized ambiguity probability has as its set of subsequential limits the range of this nonconstant positive theta function times the stated prefactor; if p is rational the set is finite. Nonconstancy follows, for example, by integrating its first Fourier coefficient: unfolding to the real line gives the positive Gaussian Fourier coefficient at frequency one. This is a statement about marked spectra of random matrices, not Frobenius descent or a probabilistic claim about actual primes.

## Numerical calibration

This evaluates the finite binomial sum and the predicted normalized theta factor without trying to sample the exceptionally rare ambiguity event.

```js
function check(n,p){
 const m=n-2,v=p*(1-p),w=(n-1)*p-.5,b=w-Math.floor(w),target=Math.exp(7/12+1/(24*v));
 const terms=[];let z=m*Math.log(1-p),M=-Infinity;
 for(let k=0;k<=m;k++){const s=n*z;terms.push(s);M=Math.max(M,s);if(k<m)z+=Math.log((m-k)/(k+1))+Math.log(p/(1-p));}
 const normal=Math.exp(M+Math.log(terms.reduce((s,x)=>s+Math.exp(x-M),0))+(n/2)*Math.log(2*Math.PI*n*v));
 let T=0;for(let k=-20;k<=20;k++)T+=Math.exp(-((k-b)**2)/(2*v));
 return [n,p,b,normal,target*T];
}
console.log([200,201,1000,1001].flatMap(n=>[.5,.3,.7].map(p=>check(n,p))));
```
