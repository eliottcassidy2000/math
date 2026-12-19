# All-width breakpoints in the Erdős 367/935 square/cube crossover

The [triple crossover](https://github.com/eliottcassidy2000/math/blob/848f4b921662f18c9d209331050ac609cb603363/research/heraclitus-erdos367-935-critical-square-cube-ratio-profile.md) has breakpoints exactly at squares of squarefree integers. For a window of **any fixed width k**, its full breakpoint set is the set of products `∏ p^(2e_p)`, finite support, in which each prime exponent is independently allowed to range over the following integer interval:

    a_p = floor(k/p²) − ceil(floor(k/p²)/p),
    b_p = ceil(k/p²) − floor(ceil(k/p²)/p),
    a_p ≤ e_p ≤ b_p.

In particular the first breakpoint is S_min=∏p^(2a_p). The second is **q² S_min, where q is the smallest prime whose cube does not divide k**. At width 8 the first two breakpoints are 4 and 36, not 1 and 4. At width 9 they are 4 and 16; at width 16 they are 16 and 144. At width 216 the first ratio is 25 because both 2³ and 3³ divide 216. The ratio can be made arbitrarily large by choosing widths divisible by the cubes of an initial segment of the primes.

This concerns the sequential fixed-width natural-density crossover from the [star-law theorem](https://github.com/eliottcassidy2000/math/blob/1a950b752694f34610cee0dab7b037bbc303720b/research/riemann-erdos367-935-square-cube-critical-crossover.md), not bounds on the largest individual powerful-part windows.

## Prime-local counts and weights

Write S=P/V for the product of all exact-square contributions at the k named sites. At a prime p first expose the start modulo p². The number m of p² multiples in the window is floor(k/p²) or ceil(k/p²), with probabilities 1−(k mod p²)/p² and (k mod p²)/p², omitting a branch of weight zero. Conditional on that address, expose the next base-p digit. The number j of p³ multiples among those m is floor(m/p) or ceil(m/p), with probabilities 1−(m mod p)/p and (m mod p)/p. Hence e=m−j. For fixed m the attainable interval is [m−ceil(m/p),m−floor(m/p)]. As m increases by one, these intervals overlap or touch as integer intervals: the next lower endpoint is at most the old upper endpoint plus one. The interval is a singleton iff m is fixed and divisible by p, i.e. iff p³ divides k.

The positive cubic tilt does not remove any of these possibilities. It also gives an exact weight recursion. Define H_p(j)=E[p^((2/3) Σ_(i=0..j−1) v_p(U+i))] for Haar U. If j=px+r with 0≤r<p, then

    H_p(j) = (1−r/p) p^(2x/3) H_p(x)
           + (r/p) p^(2(x+1)/3) H_p(x+1).

Omit a term whose coefficient is zero. The bases are H_p(0)=1 and H_p(1)=(1−1/p)/(1−p^(−1/3)). This follows by exposing U modulo p: the active quotients form a consecutive window, now of size x or x+1. For j≥2 the recursion decreases. Likewise, in the original window, after fixing the mod-p³ phase, the j active cubic quotients are consecutive. Multiply the branch weight of (m,j) by p^(2j) H_p(j), combine equal values of e=m−j, and normalize by the sum. This is the exact star-law prime factor, including primes whose square can occur at more than one site.

The coordinates are independent under the inherited star law. At p²>k, e∈{0,1} and the probability of e=1 is at most k/p² (the branch has no cubic tilt, and its normalization is at least one). Therefore the all-zero event on the sufficiently large primes has positive probability, and every supported finite set of exponents yields a positive atom. There is no further global restriction.

## Breakpoints, initial segment, and growth in width

For G_k(c)=E_*[min(1,(S/c)^(2/3))], a supported atom s gives a negative derivative jump of exactly 2 Pr_*(S=s)/(3s) in magnitude. No other values are breakpoints. For S_min<c<q²S_min only the first atom contributes an unsaturated branch, giving

    G_k(c) = 1 − Pr_*(S=S_min)(1 − (S_min/c)^(2/3)).

Its probability is the product of the exact local probabilities above. Truncating that product at P>√k gives an upper bound; multiplying by max(0,1−k/P) gives a lower bound. This is a truncation error for the exact product, separate from numerical rounding.

The minimum breakpoint itself grows exponentially with width:

    log S_min = 2k Σ_p (p^(−2)−p^(−3)) log p + O(√k).

Indeed a_p=k(p^(−2)−p^(−3))+O(1) for p≤√k and zero beyond. The Chebyshev bound on Σ_(p≤x)log p yields both the floor error and the missing tail at O(√k). This is a statement about the deterministic support endpoint across widths, not an exchange of the width limit with the tail limit.

## Replay of all local support intervals in the finite test bank

```js
function bounds(k,p){
 const m=Math.floor(k/p**2),M=Math.ceil(k/p**2);
 return [m-Math.ceil(m/p),M-Math.floor(M/p)];
}
let checks=0;
for(const p of [2,3,5,7,11,13,17,19,23,29,31]){
 const d=p**3,H=p**2;let count=new Int16Array(d+1);for(let n=0;n<d;n++)count[n+1]=count[n]+Number(n%H===0&&n%d!==0);
 for(let k=1;k<=3*p**2+8;k++){
  const res=new Set();for(let n=0;n<d;n++){
    const end=n+k,l=Math.floor(end/d),r=end%d;res.add(l*count[d]+count[r]-count[n]);
  }
 const [a,b]=bounds(k,p);
 if(Math.min(...res)!==a||Math.max(...res)!==b||res.size!==b-a+1||(a===b)!==(k%d===0))throw Error([k,p,a,b]);checks++;
 }
}
console.log(checks);
```

The replay enumerates mod-p³ start phases and checks 10162 prime-width pairs, including the first forced powers and the singleton criterion.
