# Clustered deletions give a two-regime variance dimension, including superlinear variance at arbitrarily high density

This is the nonflat spectral counterpart of [Shannon's Singer difference-set sieve](https://github.com/eliottcassidy2000/math/blob/1a37801ad954cfa31b7ae7592df8d6e7fc7ece47/research/shannon-erdos25-difference-set-sieves-singer-variance-dimension.md) and [Riemann's critical-energy test](https://github.com/eliottcassidy2000/math/blob/361dcfe00ed0d453082ea31e827af8d746be129e/research/riemann-erdos25-mellin-variance-critical-moment.md). The original Erdős #25 has one forbidden residue per distinct modulus; this is an extended independent model with several residues at one modulus.

Fix 0<alpha<1. Let n_i be pairwise coprime integers increasing at least geometrically, with k_i=floor(n_i^alpha), and delete a cyclic interval of k_i consecutive residues mod n_i. The interval locations may be arbitrary. Let delta=product(1-k_i/n_i)>0 and V(H) the variance of the H-window survivor count in the independent CRT probability space. Then

    limsup_(H→∞) log(1+V(H))/log H
       = beta(alpha) = max(2 alpha, 3-1/alpha)
       = 2 alpha       for alpha<=1/2,
         3-1/alpha     for alpha>=1/2.

In fact the dyadically sampled critical energy sum_j V(2^j)/2^(j s) is finite for s>beta(alpha) and infinite for s<=beta(alpha). In particular at alpha=1/2 the interval deletion model has exponent **one** rather than Singer's one-half, even with identical cardinality scale and arbitrarily high density. For alpha>1/2 the exponent is superlinear and tends to two as alpha approaches one. With sufficiently lacunary moduli one can simultaneously have V(H_j)→0 on a subsequence. Density alone does not control even sublinearity in the multi-residue extension.

## 1. A general upper bound using two independent spectral prices

For the local allowed mask f_i on Z/n_i use normalized Fourier coefficients. Its mean is delta_i=(n_i-k_i)/n_i. For a nonzero frequency u,

    |hat f_i(u)/delta_i| <= k_i/(n_i-k_i),

since the nonzero coefficient of the complement is minus that of the forbidden set. Parseval gives the second, independent price:

    sum_(u≠0) |hat f_i(u)/delta_i|^2 = k_i/(n_i-k_i).

These work for arbitrary forbidden sets of the prescribed size, not just intervals. In a finite CRT truncation, partition nonconstant characters by their active coordinate subset S and d=product_(i in S)n_i. The resulting distinct frequencies lie among a/d for a=1,...,d−1. Some active-coordinate frequencies can be imprimitive when n_i are composite, but none is zero and the product CRT map is injective. This does not require all active frequencies to be primitive.

Let D_H(u)=sum_(j=1)^H exp(2 pi i j u). The contribution V_d(H) from this nonempty subset S is nonnegative, and at most each of the following:

    H^2 delta^2 product_(i in S) k_i/(n_i-k_i)
    delta^2 product_(i in S)(k_i/(n_i-k_i))^2 * r(d-r),

where r=H mod d. The first estimates |D_H| by H and uses the total spectral mass; the second uses the maximum individual weight and the exact identity sum_(a=1)^(d−1)|D_H(a/d)|²=r(d−r). The latter from orthogonality holds even when only some residues are active. Since delta^2 absorbs the reciprocal density denominators, k_i<=n_i^alpha gives

    V_d(H) <= min(H² d^(alpha-1), d^(2alpha), H d^(2alpha-1)).

All finite truncations obey this inequality uniformly. For the infinite compact product use L² convergence of the masks (summable deletion probabilities), hence fixed H-window counts converge in L².

Let epsilon>0 be small with epsilon<1-alpha. The sum of d^(-epsilon) over all finite subsets is product_i(1+n_i^(-epsilon))<infinity by geometric growth. Multiply the above bound by d^epsilon and separate three ranges.

* d<=H: d^(2alpha+epsilon)<=H^(2alpha+epsilon).
* H<d<=H^(1/alpha): H d^(2alpha-1+epsilon) is maximized at one of the endpoints, giving at most max(H^(2alpha+epsilon), H^(3-1/alpha+epsilon/alpha)).
* d>=H^(1/alpha): H² d^(alpha-1+epsilon) decreases with d, attaining H^(3-1/alpha+epsilon/alpha) at the endpoint.

Thus V(H)<=C_epsilon H^(beta+epsilon/alpha), uniformly in integer H. This proves the upper exponent and convergence of the dyadic energy for s>beta. It also proves an upper envelope for every geometry with those deletion cardinalities. A bound based solely on the single-frequency norm, or solely on Parseval, would miss the change at alpha=1/2.

## 2. Two actual interval witnesses attain the two regimes

Condition on the starting phase at a single coordinate i. The conditional mean of the total H-window count equals (delta/delta_i) times that coordinate's allowed count, because other coordinates are independent. Hence V(H)>=(delta/delta_i)^2 Var(X_i(H)), where X_i counts the forbidden interval and the sign is immaterial.

Take n=n_i, k=k_i, k<=n/8 for sufficiently late clocks.

* If n/4<=H<=n/2, with probability at least 1/8 the length H-window contains all k forbidden sites, and with probability at least 3/8 it contains none. Therefore Var(X)>=k²/32 (using Var(X)=E[(X-X')²]/2 for independent copies). On a dyadic H in this interval we have H comparable to n, and k² comparable to H^(2alpha).
* If k/4<=H<=k/2, the window lies entirely inside the forbidden band with probability at least k/(2n), and it misses that band with probability at least 1/2. Thus Var(X)>=kH²/(4n)>=k³/(64n). Choosing a dyadic H in this interval gives a lower bound proportional to H^(3-1/alpha).

The dyadic subsequences tend to infinity in each case. Choose the first for alpha<=1/2 and the second for alpha>=1/2. This gives the matching lower exponent, and infinitely many dyadic critical-energy terms bounded below by a fixed positive constant. No assumption on the interval location was needed.

The switch at alpha=1/2 is geometrically meaningful: a long containing window wins below the switch, a short window swallowed by the deleted interval wins above the switch. The local deleted fraction remains k/n→0 either way.

## 3. High density and quiet lengths

Choose the n_i to be distinct sufficiently large primes, with arbitrary further lacunarity; the elementary infinitude of primes suffices. By starting late and growing fast one can make sum_i k_i/n_i as small as desired.

Put M_j=product_(i<=j)n_i. At H=M_j the finite initial sieve has a constant H-window count. Let E_H be the number of sites lost when adding the tail constraints. In the compact model 0<=E_H<=H and E[E_H]<=H sum_(i>j)k_i/n_i, hence

    V(M_j) <= E[E_(M_j)^2] <= M_j² sum_(i>j) k_i/n_i.

Choose successive moduli so large that the right side tends to zero. This does not change the upper/lower exponent argument. Thus even superlinear limsup growth coexists with arbitrarily quiet lengths and density arbitrarily near one.

For actual natural-start windows, impose finite delayed start at least n_i on every deletion. For a fixed H, among starts at most X, a tail modulus active before X+H deletes at most k_i((X+H)/n_i+1)<=2 k_i(X+H)/n_i positions. Tail moduli larger than X+H are inactive. Summability bounds the mean square of the finite-versus-infinite count difference by a constant (depending on H) times the reciprocal density tail. Finite CRT averages therefore pass to natural-start density and variance. Without delays an infinite family of intervals containing zero can delete every fixed small integer, so this condition matters.

## 4. Finite integer controls

The two interval variance lower bounds were tested by 5711 integer evaluations over n=32,...,180, 4<=k<=floor(n/8), and the indicated long/short endpoint windows. No Fourier rounding is involved.

```js
let checks=0;
for(let n=32;n<=180;n++)for(let k=4;k<=Math.floor(n/8);k++){
 for(let H of [...new Set([Math.ceil(n/4),Math.floor(n/2),
                            Math.ceil(k/4),Math.floor(k/2)])]){
  let ss=0;
  for(let x=0;x<n;x++){
   let c=0;for(let j=1;j<=H;j++)c+=((x+j)%n<k);
   ss+=c*c;
  }
  let v=n*ss-(H*k)**2;
  if(H>=n/4&&H<=n/2&&v*32<k*k*n*n)throw [n,k,H,"long"];
  if(H>=k/4&&H<=k/2&&v*64<n*k**3)throw [n,k,H,"short"];
  checks++;
 }
}
if(checks!==5711)throw Error("checks");
```

## Three fresh archived connections

- [March THM-135 interval tournament overtakes Paley at p=19](https://github.com/eliottcassidy2000/math/commit/8f9c13b8ff50fd0072f68cd594785d09978f2919): the contrast between concentrated Dirichlet-kernel spectrum and flat Paley spectrum is literal. Here the max-frequency price is larger for a packed interval; the two witness windows quantify its change of variance exponent. No Hamiltonian-path extremality is inferred.
- [July THM-683 interval pair correlation via rational rotations](https://github.com/eliottcassidy2000/math/commit/b7d165350276dde284231566178de36e151a4ae3): preserve the band geometry instead of treating a rare-event count as uniform occupancy. Here we can avoid any multiplicative discrepancy theorem by selecting the two exact fully covered/fully missed additive windows.
- [December equal-area Mondrian two weighted axis charts](https://github.com/eliottcassidy2000/math/commit/dfa49f77c3e69a16edfc40ae1e6fd8d86a2c4b06): one coordinate chart can impose a different scale and the true common period is a marked lcm. Here the large CRT periods produce a guaranteed quiet-window subsequence despite the worst-scale spectral peaks. This is a transport of the exact period mechanism, not a tiling theorem.

The original distinct-modulus condition and arbitrary overlaps are not resolved. Nor is any inference drawn about consecutive-prime Gilbreath.
