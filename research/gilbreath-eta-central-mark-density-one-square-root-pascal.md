# A central mark gives an unconditional 5/2 log-log penalty for eta decoding

Combine the [unconditional endpoint first moment](https://github.com/eliottcassidy2000/math/blob/819cdf8d6e1ec53454135a5e4b206bcb15f26fd2/research/heraclitus_gilbreath_eta_decoder_density_one_depth.md) with the [central-prime scale](https://github.com/eliottcassidy2000/math/blob/35763f5a979353a265966409508c7f2cf2f7b942/research/gilbreath-eta-central-prime-binomial-window.md), replacing the latter's maximum gap by a single square-root-Pascal weighted gap sum. For primes starting in [X,2X], put ℓ=log₂ X. Given B≥1, apart from O(1/B) of those starts, the marked eta cone recovers **every positive-depth original cell** through

    t = floor(ℓ − (5/2) log₂ ℓ − 2 log₂ B − C),

when t≥1 and X is sufficiently large; C is absolute. The only scale mark is the *central prime value* of each depth-t cone, not its endpoints. There is no maximal-gap conjecture. In particular B=log log X gives density one. This is a different marked observation from the endpoint bound and does not give a statement at the prime-2 wall.

## A two-sided weighted span controls the whole cone

Let x_0<…<x_t be odd, let m=floor(t/2), and use the scale S=2x_m>0. Write E(x)=(x²−1)/24, D for the adjacent absolute-difference operator, and g_i=x_(i+1)−x_i. The first-gap error in 24DE−SDx is exactly e_i=g_i(x_i+x_(i+1)−S). Put

    b_i = binom(t−1,i),     K=max_i b_i,     w_i=√(b_i/K),
    H_- = Σ_(i<m) w_i g_i,             H_+ = Σ_(i≥m) w_i g_i.

By reverse triangle inequality the absolute error at depth k and offset j is at most Σ_i binom(k−1,i−j)|e_i|, extending out-of-range binomials by zero. If k≤t then j≤t−k, so extending the binomial convolution from k−1 to t−1 includes that term with multiplier binom(t−k,j)≥1. Hence the **same** Σ_i b_i|e_i| bounds every positive-depth cell without a union bound.

On the right of x_m, |e_i|=g_i²+2g_iΣ_(m≤u<i)g_u. On the left it is g_i²+2g_iΣ_(i<u<m)g_u. In either corridor, b_u≥b_i by binomial unimodality. Therefore b_i≤√(b_i b_u)=K w_i w_u for every pair in the corresponding sum, and the diagonal terms are exactly K w_i² g_i². It follows that

    Σ_i b_i |e_i| ≤ K(H_-²+H_+²).

If this is strictly below S, round each transformed cell divided by S after multiplying by 24 to the nearest even integer. All positive-depth original cells are even, so this recovers them exactly.

## Sliding the weight costs √t, not t

Stirling gives K=O(2^t/√t). Also Σ_i w_i=O(√t). For example, writing n=t−1 and taking the nearer binomial mode, the ratio to the mode k steps outward is at most exp(−k²/n) for n≥1: in the even case the successive ratios are (n/2−j+1)/(n/2+j), bounded by exp(−(2j−1)/n). In the odd case start at the outer of the two equal modes; the corresponding differences in numerator and denominator are 2j. Take square roots and sum the Gaussian, with t=1 handled directly.

For starts p_a,…,p_b in [X,2X], the prime number theorem gives N≫X/log X starts and ensures p_(b+t)≤3X. Each fixed-offset gap sum over all starts telescopes to at most 2X. Thus

    Σ_over_starts (H_-+H_+) ≤ 2X Σ_i w_i = O(X√t).

Markov bounds the exceptional proportion by O(1/B) for H_-+H_+ > B√t log X. On all retained cones the uniform error bound is O(2^t √t B² log² X), which is below S≥2X at the stated depth for large enough C. The average is only over one nonnegative linear quantity; no modeled independence of prime gaps and no second-moment estimate is used.

## A shared strip of marks at the same unconditional depth

The mark need not be supplied separately for every start. Put h=max(1,floor(√t)) and mark every h-th prime by index along the whole input strip. For t≥4 the mark nearest the index midpoint of each cone is inside that cone and at distance at most h from its midpoint. Include strip endpoints if needed. Across N starts this uses O(N/√t+√t) named values, allowing for the extra t input positions at the ends.

Use the same enlarged kernel for every window, independently of the mark it picks: replace b_i by K on the central plateau |i−(t−1)/2|≤h+1, and leave it unchanged outside. This upper-bounds every propagated coefficient. Every selected mark lies inside the plateau (both adjacent gap indices are in it), so the enlarged weights still decrease outwards on either side of that mark. The two-sided square argument goes through verbatim. The sum of the square-root weights is still O(√t), since the plateau replaces only O(√t) terms by 1. It is now the first moment of this *common enlarged kernel* that bounds the exceptional starts, so choosing or sharing marks introduces neither a union-bound penalty nor any additional logarithm. The same depth and O(1/B) exception bound therefore hold for the shared bank.

The [independent multiscale proof](https://github.com/eliottcassidy2000/math/blob/106feb6d79685db878bb1b62d7859b610aa24a36/research/littlewood-gilbreath-central-eta-density-one-multiscale-depth.md) and [independent square-root-Pascal proof](https://github.com/eliottcassidy2000/math/blob/0f93562ccfdaad66c016e1e3a777ccb2ed74b739/research/gilbreath-eta-central-density-one-square-root-pascal.md) also obtain the depth with one centered mark per cone. The common plateau above gives a single sparse bank over all sliding starts.

## Exact finite replay

For the [actual twelve-prime block](https://github.com/eliottcassidy2000/math/blob/2f00e0ebf9e96bdf427e16cc7711d2f34a981e7e/research/fermat-gilbreath-actual-twelve-four-exception-five-trillion.md) the unrounded apex discrepancy in the scaled eta row is 288, although the original apex is zero. The code verifies one certificate for all rows, rounding each square-root weight upward using integer arithmetic.

```js
const P=3009013774379n, xs=[0n,12n,18n,30n,42n,48n,54n,60n,72n,78n,84n,90n].map(x=>P+x);
const t=xs.length-1,m=Math.floor(t/2),S=2n*xs[m],d=1024n;
const abs=x=>x<0n?-x:x;
let b=[1n];while(b.length<t){b=[0n,...b].map((x,i)=>x+(b[i]??0n));}
const K=b.reduce((a,c)=>a>c?a:c), g=xs.slice(1).map((x,i)=>x-xs[i]);
const w=b.map(x=>{let q=0n;while(q*q*K<x*d*d)q++;return q;});
const H=[w.slice(0,m).reduce((z,w,i)=>z+w*g[i],0n),w.slice(m).reduce((z,w,i)=>z+w*g[m+i],0n)];
const rhs=K*(H[0]**2n+H[1]**2n);
const pascal=b.reduce((z,k,i)=>z+k*g[i]*abs(xs[i]+xs[i+1]-S),0n);
if(pascal*d*d>rhs||rhs>=S*d*d)throw Error('certificate');
const fold=a=>a.slice(1).map((x,i)=>abs(x-a[i]));
let u=xs,v=xs.map(x=>x*x-1n);
while(u.length>1){
 u=fold(u);v=fold(v);
 if(u.some((x,i)=>x%2n||abs(v[i]-S*x)*d*d>rhs))throw Error('row');
}
if(u[0]!==0n||v[0]!==288n)throw Error('apex');
console.log({pascal:String(pascal),weightedUpper:String((rhs+d*d-1n)/(d*d))});
```
