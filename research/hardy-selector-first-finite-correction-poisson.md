# First finite-size correction for the fixed-quota selector

[Euler's coupling](https://github.com/eliottcassidy2000/math/blob/f0c0ccfa9e881e715e8fdede4320e778e763da9d/research/euler-selector-finite-poisson-and-edit-transfer.md) gives an O(N^−1/2) comparison with a Poissonized core. Its first-order discrepancy has an explicit signed correction.

Let a fixed forbidden-pair graph be supported on K of N physical labels; omit exactly r distinct labels uniformly. Assume r and K are both between fixed positive multiples of √N. Let λ=rK/N. Let a_j be the probability that j iid uniform labels from the core are mutually compatible, counting a duplicate as compatible with itself. Use the same finite graph for
[
Q(x)=e^{-x}\sum_{j\ge0}a_j x^j/j!.
]
The fixed-quota success probability satisfies, uniformly over all forbidden-pair graphs,
[
P=Q(\lambda)+\frac{\lambda^2}{2K}Q'(\lambda)
                  -\frac{\lambda^2}{2r}Q''(\lambda)+O(N^{-1}).
]
The implied constant depends only on the bounds for r/√N and K/√N. No limiting kernel or independence of the physical omissions is assumed.

## Two corrections, one cancellation

Write b_j for compatibility when j core labels are sampled distinctly. The event of two different label-equalities among j independent draws has probability O(j^4/K²): this remains true when the two equalities share a position. Conditional on exactly one duplicated pair and no other equalities, the distinct labels are uniform and the success probability is b_(j−1). Hence
[
b_j=a_j+\frac{\binom j2}{K}(a_j-a_{j-1})+O((1+j)^4/K^2).
]
For j=0,1 take the correction as zero.

The core count J is hypergeometric. Write π_j=e^−λ λ^j/j! and let S=1/r+1/K. The falling-factorial formula gives
[
\Pr(J=j)=\pi_j\{1+S(j\lambda-j(j-1)/2-\lambda^2/2)
                        +O((1+j)^4/N)\}.
]
For detail, use `Pr(J=0)=∏_(i=0)^(r−1)(1−K/(N−i))` and
`Pr(J=j)/Pr(J=0)=(K)_j(r)_j/[j!(N−K−r+j)_j]`.
Expand their logarithms through the linear scales 1/r and 1/K. The first formula contributes −λ²S/2; the second contributes jλS−j(j−1)S/2. The quadratic remainders and the exponential remainder have the stated polynomial bound for j≤N^(1/12). Outside that range, the hypergeometric factorial moment E[(J)_k]=(K)_k(r)_k/(N)_k for k=floor(N^(1/12)) bounds the probability of the tail by (2λ)^k/k!, and the Poisson tail and its fixed-degree moments decay faster than N^−1. This justifies summing the errors, uniformly in the graph.

Multiplying the two expansions and taking expectations under a Poisson λ variable, the count correction is −λ²S Q''/2. The distinct-label correction is λ²(Q''+Q')/(2K), by shifting the factorial moment j(j−1). The terms in Q''/K cancel. The remaining error is O(N^−1): mixed correction terms are O((1+j)^4/N) in the summable range.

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
