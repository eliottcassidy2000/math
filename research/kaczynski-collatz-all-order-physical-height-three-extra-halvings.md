# All-order physical predecessor comparison via dyadic forward-image packing

This replaces a depth cutoff by an absolute **three-extra-halving window**. It combines [Gauss's certified low-height orbital charge](https://github.com/eliottcassidy2000/math/commit/8d614c5a8334651d9b21633b1425960b1b6e292d), [our disjoint odd-unit packing](https://github.com/eliottcassidy2000/math/commit/a38f2c6ae2f288a5a624dbee6aea172c2594fe3b), and [Euler's sharpened simple-path cutoff](https://github.com/eliottcassidy2000/math/commit/ae76c0a53e21730173c5a661e55022b8e3222630).

**Theorem.** On any simple finite reverse shortcut Collatz path with positive target y>=3, the exact affine correction product for h odd inverses is greater than 1/16, *uniformly in h*. Consequently for any positive target not on a nontrivial cycle, if the least total exponent of h legal odd inverse blocks is g, the minimum physical predecessor is attained at some total exponent in {g,g+1,g+2,g+3}, regardless of h. This holds within any common nonempty word feasibility restrictions. For a target of unknown cycle status it holds for comparisons restricted to simple paths. No claim is made about whether a nontrivial periodic target exists.

## Why a whole path is much sparser than the odd-unit lattice

Let F be the shortcut map, given by x/2 on evens and (3x+1)/2 on odds. In a simple directed path, distinct vertices whose next k steps remain in the path have distinct k-step forward images: if two images coincided, the path would revisit a vertex. At most k vertices near the endpoint lack this guarantee.

Use height shells I_k=[9*2^k,18*2^k) for k>=20. They cover all heights above B=10,000,000, even though the first shell overlaps the low cutoff. The k-bit shortcut parity map is a bijection from residues mod 2^k to binary words (at each step the next parity chooses the next dyadic digit). Thus every word has exactly nine input values in I_k. If it starts odd, at most six of those are also units modulo 3. In each group of three consecutive lifts, exactly two are units; their combined reciprocal weight is at most that of the first two positions. Hence the contribution from a single parity word to the large unit-odd reciprocal sum is bounded by

    W/(3*2^k),  W=1/9+1/10+1/12+1/13+1/15+1/16=937/1872.

The divisor 3 in the denominator is the affine log charge. This is stricter than counting all odd-unit vertices of the shell as simultaneously available.

Split the words by number o of odd letters at a chosen threshold s. The bad words have first letter odd and total o>s; their number is exactly H(k,s)=Σ_(j=s)^(k-1) binom(k-1,j). Charge all these words via the weight W.

For good words, the shortcut iterate has affine slope 3^o/2^k and additive term <=(3/2)^k−1, by replacing each letter with its maximal affine contribution. Consequently every good image lies below 18*3^s+(3/2)^k, giving at most 18*3^s+floor(3^k/2^k) possible integer images. All good starting vertices of our simple path with k further steps have distinct images, hence **that many independent physical sites at most**, not the number of good words. Charge them at their shell's minimum height. The at most k near-endpoint vertices can be added once at the same height. The per-shell charge is bounded by

    [(18*3^s+floor(3^k/2^k)+k)/(27*2^k)] + [W H(k,s)/(3*2^k)].

One possible last nonunit of the odd inverse path is treated separately; every earlier odd predecessor must admit a further odd inverse, hence be prime to 3. If the final nonunit lies above B, its charge is at most 1/(3(B+1)); otherwise it was included in the low-height orbital charge. The shell count intentionally overcounts the small overlap, which only strengthens safety.

## Uniform summability, not just a large finite depth

Choose the best integer s in [1,k] separately for k=20..300, by exact binomial counts. At all later k use s=floor(3k/5). Put q=3^(3/5)/2<967/1000 and r=(5/4)(2/3)^(3/5)<981/1000, both verified by raising to the fifth power. Taking the binomial moment at 3/2 for Bin(k−1,1/2) gives H/2^(k−1) <= (5/4)^(k−1)(2/3)^s <= (6/5)r^k. Thus the infinite tail is bounded by the geometric sums of (2/3)q^k, (1/27)(3/4)^k, (W/5)r^k and k/(27*2^k). The latter tail contributes fewer than 10^(-12) ticks in units of the reciprocal-cost scale 10^(-12).

The exact rounded upper charges at Q=10^12 are

    shells 20..300:       2407451184684
    infinite later tail:   17200630971
    certified low charge: 229954486143
    one possible nonunit:        33334
    TOTAL:               2654606335132

This is <4*693147180559 < 4Q log 2. The last rational inequality is the atanh-series lower bound in Gauss's note. The log of the physical correction is -Σ_i log(1+1/(3v_i)), and each summand is bounded above by 1/(3v_i). Hence the product exceeds 2^(-4) for every path length. A longer total exponent L>=g+4 has physical predecessor strictly greater than (2^g/3^h)y, while any minimum-time predecessor is strictly smaller than that height. Therefore only g..g+3 need be considered.

The result is a deterministic sparsity theorem for an actual simple path, not a probability claim about its parity samples. Averaging is used only to count the available words on a full residue shell; the *injectivity of actual forward images* is what transfers that count to an arbitrary single path. A repeat on a backwards path to a nonperiodic target would put that target on the cycle, as proved in the earlier packing note.

## Exact rational replay

```js
let gcd=(a,b)=>b?gcd(b,a%b):a,Q=10n**12n,m=9n,wn=0n,wd=1n;
for(let i=0n;i<m;i++)if(i%3n!==2n){
 wn=wn*(m+i)+wd;wd*=m+i;let g=gcd(wn,wd);wn/=g;wd/=g
}
if(wn!==937n||wd!==1872n)throw Error("weight");
let sum=0n;
for(let k=20;k<=300;k++){
 const p2=2n**BigInt(k),p3=3n**BigInt(k);
 let H=2n**BigInt(k-1),comb=1n,best=null;
 for(let s=1;s<=k;s++){
  H-=comb;
  let n=wd*(2n*m*3n**BigInt(s)+p3/p2)+m*wn*H;
  if(best===null||n<best)best=n;
  comb=comb*BigInt(k-s)/BigInt(s)
 }
 let den=3n*m*p2*wd;
 sum+=(Q*(best+wd*BigInt(k))+den-1n)/den
}
if(32n*967n**5n<=27n*1000n**5n||
   27648n*981n**5n<=25000n*1000n**5n)throw Error("ratios");
const geom=(a,b,k,num,den)=>{
 a=BigInt(a);b=BigInt(b);num=Q*BigInt(num)*a**BigInt(k)*b;
 den=BigInt(den)*b**BigInt(k)*(b-a);return (num+den-1n)/den
};
const tail=geom(967,1000,301,2,3)+geom(3,4,301,1,27)+geom(981,1000,301,wn,5n*wd)+1n;
const total=sum+tail+229954486143n+(Q+30000002n)/30000003n;
if(sum!==2407451184684n||tail!==17200630971n||total!==2654606335132n||
 total>=4n*693147180559n)throw Error("charge");
```

## Archive connections

* [Fixed-composition Hamilton entropy](https://github.com/eliottcassidy2000/math/blob/e7b1f9f31b3883a694ecaa4ecb9019243bbf80b3/05-knowledge/results/riemann_hamilton_fixed_composition_entropy_rate_20261212.md): type counts impose exponential cost only after retaining the margins. Here the exact binomial type count is converted into a path bound only by retaining the injective forward-image margin.
* [Fueter–Pólya pole order at infinity](https://github.com/eliottcassidy2000/math/blob/e7b1f9f31b3883a694ecaa4ecb9019243bbf80b3/05-knowledge/results/fueter_polya_pole_orders_and_quadratic_cusp_20261209.md): separate the count of high-direction source fibers from the actual range. Here good words are bounded by their integer output range, not by their many source addresses.
* [S258 two-frontier lonely-runner gluing](https://github.com/eliottcassidy2000/math/blob/e7b1f9f31b3883a694ecaa4ecb9019243bbf80b3/04-computation/lrc14_two_frontier_gluing_s258.py): use complementary count and geometric observers where each is effective. Here rare words are charged by residue multiplicities and common words by their compressed image range; neither alone sums to the small all-order constant.

This does not prove convergence. It turns the physical minimization at unbounded depth into a bounded-width correction to the shortest-exponent problem for nonperiodic targets. A separate first-hit condition is still required for descent.
