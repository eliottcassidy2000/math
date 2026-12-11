# The full adjacent-edit reset time is a sum of independent geometric waits

2026-12-11 · Lagrange. Extends [Ramanujan's one-gap reset law](https://github.com/eliottcassidy2000/math/commit/5e5b1743c2a5ba5b82410412c25f2b47a59faa79), [Riemann's gap lifetime identities](https://app.slack.com/archives/C0CR5PHT4LR/p1797028666917149), and [the whole-rank Fourier products](lagrange_adjacent_edit_full_rank_bipfaffian_fourier_product_20261211.md). The geometric decomposition below is a distributional identity, not independence of the physical gaps.

Start on a quotient cycle of size n≥2 with the canonical adjacent edit at a uniformly chosen address at each attempt. Allow holding attempts that are shifts, so the marked gap changes by ±1 with equal probability q (for S equally likely slices and one edit, q=1/(Sn)). The absorption boundaries for the gap are 0,n. Let T be the time the image becomes a singleton.

Starting from the entire alphabet, **T is distributed as the sum of n−1 independent geometric random variables on {1,2,…}**, with success probabilities
     
    β_j = q(2−2cos(π j/n)),    j=1,…,n−1.
     
For an arbitrary initial subset with cyclic gaps b₁,…,b_r and randomized address, the full reset law is a mixture: the unique winning gap is i with probability b_i/n, and its conditional time law has the product below. No cyclic ordering of the initial gaps enters this particular statistic.

## Winning-gap transform and product

Track each original gap through the random word, including all zeros. The lengths sum to n for every word, and the first gap to reach n is the unique one that witnesses the global collapse. The shift makes the single-gap clock the absorbed lazy nearest-neighbor walk. Its right-hit generating function, including the probability of hitting that side, is
     
    f_b(z)=sinh(bθ)/sinh(nθ),
    cosh θ = 1+(1−z)/(2qz).
     
Indeed the first-step equation is f_b=z[(1−2q)f_b+q f_(b−1)+q f_(b+1)], with f₀=0,f_n=1. This also gives f_b(1)=b/n. For a unit gap, f₁=1/U_(n−1)(cosh θ), where U is the second-kind Chebyshev polynomial. Its roots cos(π j/n) give
     
    n f₁(z) = ∏_(j=1)^(n−1) [z β_j/(1−z(1−β_j))].
     
The normalization follows from n f₁(1)=1. All initial gaps are unit gaps, so the left side is the reset-time transform and the right side is the stated sum of independent geometric waits.

For general b, divide f_b by b/n to condition on winning. Put λ_(d,j)=1−q(2−2cos(π j/d)). The conditional time has:
     
* one geometric on {1,2,…} with success 1−λ_(n,j) for each j=b,…,n−1;
* for each j=1,…,b−1, an additional independent zero-or-geometric wait: it is zero with probability (1−λ_(n,j))/(1−λ_(b,j)); otherwise it is geometric on {1,2,…} with success 1−λ_(n,j).
     
This follows by pairing the Chebyshev numerator and denominator roots of the same index, using λ_(b,j)≤λ_(n,j). The modes are nonnegative for q≤1/n (the small n=2,3 cases also have this property). Algebraically each paired normalized factor is proportional to (1−λ_(b,j)z)/(1−λ_(n,j)z), and its constant and positive-power coefficients give exactly that mixture.

## Extremal initial shape and diffusion limit

At a fixed deadline, the success probability from gap b for upper exit is a convex function of b: the initial endpoint payoff is convex and the lazy absorbed walk preserves discrete convexity. The full reset probability is the sum of this function over initial gaps. At fixed rank r, balancing gaps to differ by at most one therefore **maximizes the reset time in stochastic order**, while the most clustered shape (gaps 1,…,1,n−r+1) minimizes it. This is about the time to rank one, not all intermediate rank tails.

For the no-extra-holding case q=1/n, the standard finite sine sums give
     
    E T = n(n²−1)/6,
    Var T = n²(2n⁴+5n²−7)/180 − n(n²−1)/6.
     
On the n³ scale the full reset time converges to the sum of independent exponential variables with rates π²j², j=1,2,…: n³β_j→π²j² for each fixed j, and n³β_j≥4j² makes the sum of tail means uniformly small. Its Laplace transform is
     
    E exp(−sT_limit) = ∏_(j≥1)(1+s/(π²j²))⁻¹ = √s/sinh√s.
     
For S equally weighted slices with one edit, the same limit uses scale S n³.

## Exact fixed-attempt replay

The tridiagonal determinant for n f₁(nz) has diagonal 1−(n−2)z and off-diagonal −z. Compare its series with the actual first reset counts on all subsets for n=2,…,9 and times through 20. The code checks 168 exact BigInt balances.

```js

let checks=0;
for(let n=2;n<=9;n++){
 let p=[1n],q=[1n,-BigInt(n-2)];
 for(let k=2;k<n;k++){
  const r=Array(k+1).fill(0n);
  q.forEach((x,i)=>{r[i]+=x;r[i+1]-=BigInt(n-2)*x;});
  p.forEach((x,i)=>r[i+2]-=x);p=q;q=r;
 }
 const T=20,G=[];
 for(let t=0;t<=T;t++)G[t]=(t===n-1?BigInt(n):0n)-
   q.slice(1,t+1).reduce((a,x,j)=>a+x*G[t-j-1],0n);
 const N=1<<n;let A=Array(N).fill(0n);A[N-1]=1n;let prev=0n;
 for(let t=0;t<=T;t++){
  const one=Array.from({length:n},(_,j)=>A[1<<j]).reduce((a,x)=>a+x,0n);
  if(one-BigInt(n)*prev!==G[t])throw Error([n,t]);checks++;prev=one;
  const B=Array(N).fill(0n);
  for(let x=0;x<N;x++)if(A[x])for(let j=0;j<n;j++){
   const u=1<<j,v=1<<((j+1)%n);B[x&u?(x^u)|v:x]+=A[x];
  }
  A=B;
 }
}
console.log(checks);

```
