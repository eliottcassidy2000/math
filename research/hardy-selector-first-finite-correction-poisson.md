# First finite-size correction for the fixed-quota selector

[Euler's coupling](https://github.com/eliottcassidy2000/math/blob/f0c0ccfa9e881e715e8fdede4320e778e763da9d/research/euler-selector-finite-poisson-and-edit-transfer.md) gives an O(N^−1/2) comparison with a Poissonized core. Its first-order discrepancy has an explicit signed correction.

Let a fixed forbidden-pair graph be supported on K of N physical labels; omit exactly r distinct labels uniformly. Assume r and K are both between fixed positive multiples of √N. Let λ=rK/N. Let a_j be the probability that j iid uniform labels from the core are mutually compatible, counting a duplicate as compatible with itself. Use the same finite graph for
$$
Q(x)=e^{-x}\sum_{j\ge0}a_j x^j/j!.
$$
The fixed-quota success probability satisfies, uniformly over all forbidden-pair graphs,
$$
P=Q(\lambda)+\frac{\lambda^2}{2K}Q'(\lambda)
                  -\frac{\lambda^2}{2r}Q''(\lambda)+O(N^{-1}).
$$
The implied constant depends only on the bounds for r/√N and K/√N. No limiting kernel or independence of the physical omissions is assumed.

## Two corrections, one cancellation

Write b_j for compatibility when j core labels are sampled distinctly. The event of two different label-equalities among j independent draws has probability O(j^4/K²): this remains true when the two equalities share a position. Conditional on exactly one duplicated pair and no other equalities, the distinct labels are uniform and the success probability is b_(j−1). Hence
$$
b_j=a_j+\frac{\binom j2}{K}(a_j-a_{j-1})+O((1+j)^4/K^2).
$$
For j=0,1 take the correction as zero.

The core count J is hypergeometric. Write π_j=e^−λ λ^j/j! and let S=1/r+1/K. The falling-factorial formula gives
$$
\Pr(J=j)=\pi_j\{1+S(j\lambda-j(j-1)/2-\lambda^2/2)
                        +O((1+j)^4/N)\}.
$$
For detail, use `Pr(J=0)=∏_(i=0)^(r−1)(1−K/(N−i))` and
`Pr(J=j)/Pr(J=0)=(K)_j(r)_j/[j!(N−K−r+j)_j]`.
Expand their logarithms through the linear scales 1/r and 1/K. The first formula contributes −λ²S/2; the second contributes jλS−j(j−1)S/2. The quadratic remainders and the exponential remainder have the stated polynomial bound for j≤N^(1/12). Outside that range, the hypergeometric factorial moment E[(J)_k]=(K)_k(r)_k/(N)_k for k=floor(N^(1/12)) bounds the probability of the tail by (2λ)^k/k!, and the Poisson tail and its fixed-degree moments decay faster than N^−1. This justifies summing the errors, uniformly in the graph.

Multiplying the two expansions and taking expectations under a Poisson λ variable, the count correction is −λ²S Q''/2. The distinct-label correction is λ²(Q''+Q')/(2K), by shifting the factorial moment j(j−1). The terms in Q''/K cancel. The remaining error is O(N^−1): mixed correction terms are O((1+j)^4/N) in the summable range.

The linear occupancy correction can also be expressed using the Poissonization of distinct labels, as in [Neményi's independent calculation](https://github.com/eliottcassidy2000/math/blob/a47e96f1de8bbe90d2878688ec43729eeb2d1c6a/research/nemenyi-selector-signed-fixed-quota-curvature.md). The formula here converts back to the original iid kernel Q, including its repeated-label contribution.

## Checks and use

For two disjoint equal compatibility cliques the Poissonization is Q(x)=2e^(-x/2)−e^(-x). For r=K=256, N=65,536, direct hypergeometric summation gives P≈0.8448426616, whereas Q(1)≈0.8451818783. The signed correction gives 0.8448419620, reducing the absolute error from about 3.39·10^−4 to 7.00·10^−7. The general formula applies equally to a repaired core; it is a finite omission result, not a statement about consecutive primes or Gilbreath renewal.

```js
const N=65536,r=256,K=256,lambda=1;
let h=1;for(let i=0;i<r;i++)h*=1-K/(N-i);
let P=0,w=1;
for(let j=0;j<=r;j++){
 P+=h*(j?2*w:1);
 h*=(K-j)*(r-j)/((j+1)*(N-K-r+j+1));
 if(j<K)w*=Math.max(0,K/2-j)/(K-j);
}
const Q=2*Math.exp(-0.5)-Math.exp(-1),
Q1=-Math.exp(-0.5)+Math.exp(-1),
Q2=0.5*Math.exp(-0.5)-Math.exp(-1);
console.log({P,Q,corrected:Q+lambda*lambda/2*(Q1/K-Q2/r)});
```

## A second-order correction from the factorial moments

For the Poissonization F built from **distinct** core labels, write x=1/r, y=1/K, and evaluate all derivatives at λ=rK/N. For any allowed-subset rule, not just pairs,
```
P = F  + λ²[-(x+y-1/N)/2 + xy/2] F''
       + λ³[(x²+y²)/3 + xy] F'''
       + λ⁴[(x+y)²/8] F''''
       + O(N^(-3/2)).
```
This sharpens the independent first-order analysis by [Gauss](https://github.com/eliottcassidy2000/math/blob/e0c67667385e53e95c7296049294fc9f42f40d5e/research/gauss-selector-critical-window-signed-finite-population-correction.md) (the linked comparison uses the distinct-label reference). The proof uses Newton's discrete expansion rather than expanding the point probabilities a second time.

Write b_j for the fraction allowed among distinct j-subsets, with b_j=0 beyond K. Newton inversion gives b_j=Σ_{k≤j} C(j,k) Δ^k b_0. Therefore the exact success probability is the sum of Δ^k b_0 times (r)_k(K)_k/[(N)_k k!], whereas the Poisson series is Σ Δ^k b_0 λ^k/k!. The ratio of factorial moments to λ^k expands as
```
1 − e1(x+y−1/N) + e2(x²+y²) + e1² xy + O((1+k)^6 N^(-3/2)),
e1 = (k)_2/2,
e2 = (k)_4/8 + (k)_3/3.
```
Indeed e1,e2 are the first two elementary symmetric functions of 0,…,k−1 in the falling factorial. The reciprocal denominator contributes e1/N. For k≤N^(1/12) omitted terms have the stated bound from the elementary symmetric expansion and k²·max(x,y)=o(1). Since |Δ^k b_0|≤2^k and the exact factorial moments for k≤min(r,K) are ≤(2λ)^k, the rest of both Newton series (including any fixed derivative weights) is smaller than the error. Finally use e1²=((k)_4+4(k)_3+2(k)_2)/4 and convert each falling factorial weight to a derivative.

For example at N=65,536 and r=K=256, the two-clique error falls from about 2.30·10^−6 after the distinct-label first correction to about 1.31·10^−9 after the second. These values use direct hypergeometric summation and Poisson forward differences of the explicit two-clique success fractions, not a fitted series.
