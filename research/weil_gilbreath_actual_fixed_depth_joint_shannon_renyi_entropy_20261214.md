# Actual prime-fold heights have full leading entropy at fixed depth

Fix d,k≥1 and ε,c>0. Let I=(x,x+H] with X≤x≤2X and X^ε≤H≤X, and suppose I contains at least cH/log X primes. Take the true row-d absolute differences of the consecutive half-gaps, choose a uniform eligible start whose entire prime cone fits in I, and let Y be its ordered vector of k adjacent heights. Logs of probabilities below are base two; log X in the scale denotes the natural log.

**Unconditional.** For every fixed 1<q<1+1/d the Rényi entropy of order q, and also the Shannon entropy, equal

    k log₂(log X) + O_(d,k,ε,c,q)(1).

For Shannon entropy the constant does not need a free choice of q. In particular the total correlation of the k heights (sum of the marginal entropies minus their joint entropy) is O(1) for fixed parameters. Their joint law is also at bounded relative entropy from k independent geometric variables of mean log X. These are information bounds on exact heights, not equidistribution or independence of their residues.

## A fixed shell has a much stronger pointwise bound than the whole tape

Use N for the number of eligible starts, N≫H/log X. Let J be the least j≥0 such that all d+k input half-gaps in the window are at most B_j=ceil(2^j log X). The total physical span bounds the number of gaps exceeding B_j; each gap lies in at most d+k observation windows. Therefore P(J=j)≪2^(−j) (including j=0).

For each fixed readout vector y in the nonnegative integer k-grid, use the joint newest-gap pivots in the [prime block sieve](https://github.com/eliottcassidy2000/math/blob/cd06dcc56fc123fee5df53c9ae64a8acae443ee5/research/weil_gilbreath_actual_fixed_depth_exact_height_periodic_run_sieve_20261214.md) and the [independent joint formulation](https://github.com/eliottcassidy2000/math/blob/89125c95949668af60084c870aca7a1992f313dc/research/gilbreath_actual_prime_fixed_depth_joint_divisibility_sieve_20261214.md). With gaps bounded by B_j, the k prescribed heights leave d−1 shape coordinates modulo common gap increment. Averaging the tuple sieve along that increment gives at most

    O( H B_j^d / (log X)^(d+k+1) )

occurrences. This bound omits the large-gap contribution entirely because we are counting only the specified shell. Upon dividing by N it gives sup_y P(Y=y,J=j)≪2^(jd)/(log X)^k. No assumption on comparison-sign frequencies is made; the count unions finitely many actual signed charts.

## Add the shells in L^q, then compare to a geometric law

Let p_j(y)=P(Y=y,J=j). For each shell use

    ||p_j||_q ≤ ||p_j||_∞^(1−1/q) ||p_j||_1^(1/q)
               ≪ (log X)^(−k(1−1/q)) 2^(j(d(q−1)−1)/q).

The coefficient series converges for q<1+1/d. Minkowski gives the same bound for the full p=Σ_j p_j without the geometric factor. Since Rényi entropy is q/(1−q) times log₂||p||_q, this is the lower bound. Shannon entropy is at least Rényi entropy of order q>1, for example with q=1+1/(2d).

For the upper bound, each output height is at most the sum of the half-gaps in its own cone, by convexity of the maximum under absolute difference (indeed it is at most their maximum). Summing over starts shows each marginal mean is O(H/N)=O(log X). The geometric law G on the nonnegative integers with mean log X has log-loss log₂(1+log X)+y log₂(1+1/log X) at y. Its k-fold product thus has cross-entropy k log₂(log X)+O(1) under p. Subtract Shannon entropy to obtain nonnegative relative entropy bounded by a constant. The entropy upper bound follows, and it also bounds the lower-order Rényi entropy. Apply the same result with k=1 to each slightly shortened marginal aperture and subtract the joint entropy to obtain the total correlation statement. Equivalently the relative-entropy chain rule against the product geometric law bounds total correlation directly.

By the [short-interval theorems of Guth–Maynard](https://arxiv.org/html/2405.20552v2), the density hypothesis holds at lengths X^(2/15+ε) for almost all integer and also almost all prime starts, and at lengths x^(17/30+ε) for every start in the applicable stated ranges. The entropy theorem itself holds on any interval meeting the density hypothesis, independently of which prime-counting estimate supplied it.

## Why this does not close a color-run problem

A box of integers restricted to one class modulo a fixed m still has entropy k log₂(log X)−k log₂(m)+O(1), the same leading term for fixed k,m. Thus this result cannot choose between parity classes or rule out a fixed-small-modulus run at growing depth. Its useful exclusion is of models that collapse exact integer heights by an unbounded information deficit at fixed depth and fixed block size. Also the constants grow with these two parameters; do not treat the result as an entropy rate for one infinite stationary process.

The [marked Laurent register](https://github.com/eliottcassidy2000/math/blob/ac4b7906b3025eaf48b2f4c6bf93554b4260b249/research/gilbreath_laurent_provenance_shared_fold_20261214.md) keeps every seed in a controlled overlap, the [phasewise time-bank splice](https://github.com/eliottcassidy2000/math/blob/776a67b7bd86edca41943c9bcc8b140f836d86e8/research/gilbreath_phasewise_bank_splicing_time_sensitive_hamming_20261214.md) concerns parity rather than heights, and the [grouped-wheel noise law](https://github.com/eliottcassidy2000/math/blob/eaa152d3f6234329e7d5e9509814643eefda2078/research/gilbreath_grouped_wheel_inverse_noise_egf_and_gaussian_transition_20261214.md) reminds us that exact algebraic reconstruction does not imply stability. The present statistic is on actual prime heights; none of those distinct transport mechanisms is assumed to describe their frequency.

## Finite replay (descriptive only)

```js
function replay(x,h,d,k,q){
 const z=new Uint8Array(x+h+1),p=[];for(let i=2;i*i<z.length;i++)if(!z[i])for(let j=i*i;j<z.length;j+=i)z[j]=1;
 for(let i=x+1;i<z.length;i++)if(!z[i])p.push(i);
 let g=p.slice(1).map((v,i)=>(v-p[i])/2);for(let r=0;r<d;r++)g=g.slice(1).map((v,i)=>Math.abs(v-g[i]));
 let N=g.length-k+1,C=new Map();for(let i=0;i<N;i++){let key=g.slice(i,i+k).join(",");C.set(key,1+(C.get(key)||0));}
 let H=0,T=0;for(const v of C.values()){let a=v/N; H-=a*Math.log2(a);T+=a**q;}
 return {x,h,d,k,q,N,support:C.size,H,renyi:Math.log2(T)/(1-q),leading:k*Math.log2(Math.log(x))};
}
console.log(replay(1000000,32768,1,2,1.5));
console.log(replay(1000000,32768,2,3,1.25));
console.log(replay(5000000,65536,3,2,1.2));
```

For example at x=10^6, H=32768, d=1, k=2 there are 2390 eligible starts, 426 distinct pairs, Shannon entropy 7.591 bits, and Rényi order-1.5 entropy 7.089 bits. These finite observations are not used for the theorem.
