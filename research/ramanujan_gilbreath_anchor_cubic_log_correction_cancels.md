# The first logarithmic correction cancels in late anchor packing

The [exact late-bank cubic constant](https://github.com/eliottcassidy2000/math/blob/9769ec272a53f96701b60414a831608c72db806f/research/gilbreath_late_anchor_exact_cubic_constant_complete_mixability_20261214.md) has a smaller error than a direct normalized-prime mesh suggests. With x=P^(1/3), h the eligible count through x, and m the total eligible count, the minimum bank size is
`m/2 − (L₃/6) h + O(h/(log x)^2)`,
where L₃=2.52430311702990…. In particular there is **no extra h/log x term** when the count is normalized by the actual cubic prime count h. If one rewrites h using x/log x, the usual second term in π(x) still appears; it is not an extra packing correction.

## Rank advance is an almost pure power

For fixed arity r≥3 put x=P^(1/r), ℓ=log x, h equal to the eligible prime count through x, and let p_i be the eligible primes in order (fixed wheel). Uniformly for p_i≤C x with any fixed C, the classical prime number theorem with its standard logarithmic remainder gives
`p_i/x = (i/h)^(1/(1−1/ℓ)) + O_C(ℓ^−2).`
To see this first expand π(xu)/π(x) using the first two terms of Li on ℓ^−3≤u≤C. The result is `u−u log(u)/ℓ+O_C(u(1+|log u|)^2/ℓ²)`. The O-term is uniformly O_C(ℓ^−2), since u log²u is bounded there. The same first-order expansion holds for u^(1−1/ℓ). Below ℓ^−3 both the normalized count and that power are bounded by monotonicity at the cutoff, where they are O(ℓ^−3). Removing a fixed finite set of wheel primes changes normalized counts by O(1/h). Inverting the power is Lipschitz uniformly on the resulting bounded interval. Unlike an additive first-order error, a **common positive power does not change a product threshold at one**. Its uniform additive remainder moves the product by only O_r(ℓ^−2).

## Quantitative transfer on rank coordinates

Use the [fixed-arity continuum product threshold](https://github.com/eliottcassidy2000/math/blob/main/research/ramanujan_gilbreath_late_anchor_exact_cubic_constant_mixability.md), L_r for uniform normalized ranks (from [Wang–Peng–Yang's decreasing-density theorem](https://sas.uwaterloo.ca/~wang/papers/2013Wang-Peng-Yang-FS.pdf#page=9)). If t disjoint feasible r-tuples exist, replace their factors by the first rt eligible primes in order. Since t≤h, their ranks are bounded by r and the product of their rank coordinates is at most 1+O_r(ℓ^−2). Jitter each prime rank i/h uniformly into ((i−1)/h,i/h], and randomize the r positions within a uniform random tuple. This gives an exact coupling of r continuously uniform marginals on [0,rt/h]. Jittering decreases the product; rescale all coordinates down by (1+O_r(ℓ^−2))^(1/r) to restore the exact product threshold. Thus rt/h≤L_r+O_r(ℓ^−2).

Conversely start with an extremal coupling on [0,L_r], shrink the entire interval by a constant times ℓ^−2, and partition it into J=ceil(ℓ³) equal cells. Products stay strictly below one after both the mesh upper rounding and the conversion from ranks to actual normalized primes via the common-power approximation. For each tuple of occupied cells, take the floor of K times its coupling mass, where K=(1−ℓ^−2)L'h/r and L' is the shrunk endpoint. The r uniform marginals give total cell demand ≤(1−ℓ^−2)L'h/J, while the available number of rank points is at least L'h/J−1. For large x demand never exceeds supply. Floors lose at most J^r, negligible compared to h/ℓ². Hence the maximum number of disjoint r-factor products is
`(L_r/r)h + O_r(h/(log x)^2)`.
At r=3, bins with at least four factors contribute only O(π(P^(1/4))log P)=o(h/(log x)^2), because each uses a different prime below P^(1/4) once duplicates are removed. Pair the leftovers as in the leading-term proof and divide the triple gain by two. This yields the claimed late-bank formula. No assertion about the next nonzero packing coefficient, the distinct-incidence bank, or the live Gilbreath fold is made.

Finite replay checks the rank approximation, not the asymptotic: at x=10^6, for all p≤3x the maximum error drops from about 0.238 on uncorrected ranks to 0.0104 after the common power.

```js

const N=4000000,B=new Uint8Array(N+1),p=[];
for(let n=2;n<=N;n++)if(!B[n]){p.push(n);if(n*n<=N)for(let j=n*n;j<=N;j+=n)B[j]=1;}
for(let x of [1000,10000,100000,1000000]){
 const h=p.findIndex(y=>y>x),l=Math.log(x),lam=l/(l-1);let err=0,raw=0;
 for(let i=0;p[i]<=3*x;i++){
  let v=p[i]/x,q=(i+1)/h;
  err=Math.max(err,Math.abs(v-q**lam));raw=Math.max(raw,Math.abs(v-q));
 }
 console.log({x,raw,err,scaledErr:err*l*l});
}
```
