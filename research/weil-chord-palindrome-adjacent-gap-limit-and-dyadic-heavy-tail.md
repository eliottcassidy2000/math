# A limiting adjacent-gap law for balanced chord palindromes

The [exact rank oracle](https://github.com/eliottcassidy2000/math/blob/074ee1c0c4d659f371274cf113fa35f5be9b40d0/research/chord-palindrome-exact-adjacent-gap-quantiles.md) gives finite adjacent quantiles. Here is their limiting law. For a uniform adjacent pair of balanced half-words of length 2m beginning with 1, divide the positive Hamilton-score drop by 2^(2m). The result converges in distribution to
```
Y = U S(A,B)
S(A,B) = 2^A + 2^B − 2^(−A) − 2^(−B) + 3·2^(−A−B−2),
```
where U is uniform on [0,1] and A,B are independent with P(A=j)=2^(−j−1), all three variables independent. In particular the limiting CDF is the explicit mixture of uniform distributions on [0,S(A,B)]. Truncating both geometric indices at T costs at most 2^(1−T) in absolute CDF error.

The tail is heavy and has a **nonconstant dyadic phase**. Uniformly for 1≤y≤2,
```
2^k P(Y>2^k y) = 1 − y/3 + O(k·2^(−k)).
```
Hence x P(Y>x) tends to 2/3 on dyadic thresholds and to 3/4 on thresholds 3·2^(k−1). The scaling law has infinite mean. The mean of the finite, normalized codebook instead grows like **sqrt(πm)/2**.

## Derivation from the binary pivot

By the [affine carry law](https://github.com/eliottcassidy2000/math/blob/0957ebf16a6f92d330282a0883c37604a2a08eaa/research/chord-palindrome-pruning-binomial-rank-screen.md), the lower address in an adjacent pair ends in 0 1^a 0^b, a≥1, b≥0, with remaining prefix L of length ℓ=2m−a−b−1. The gap is Kz+C+2d, where z is L with its leading bit stripped (as an integer), d its final bit, and
```
K = 6 + 2^(a+2)(4^b−1) + 2^(b+3)(4^(a−1)−1).
```
Sampling a lower address uniformly is sampling a balanced word with its final rank removed, a negligible change as m→∞. Any fixed collection of positions other than the leading 1 becomes uniformly random and independent: its exact probability is a ratio of binomial coefficients, which tends to 2^(−number of positions). In particular the fixed suffix 0 1^a 0^b has limiting probability 2^(−a−b−1), independently of any fixed initial segment after the leading 1. These suffix probabilities sum to one, so they also give tightness of the pivot types. Conditional on a fixed type, the first J digits of z / 2^(ℓ−1) tend to J fair bits, while the remaining digits move it by at most 2^(−J). This gives an independent uniform limit. The terms C and 2d vanish under normalization for each fixed type. Put A=a−1,B=b and simplify K / 2^(a+b+2) to obtain S.

## Tail and phase

Write x=2^k y. If both indices are <k−1, then S<x for k≥2. The event both are ≥k−1 has probability O(2^(−2k)). On the part A≥k−1, B<k−1, replace S by 2^A in the conditional tail (1−x/S)_+. The function s↦(1−x/s)_+ is 1/x-Lipschitz on s>0, and the scale error is ≤2^B+3. The sum of 2^B weighted by its law over B<k−1 is (k−1)/2. Together with the probability of A≥k−1, and accounting for the analogous piece with A and B exchanged, this changes the tail by O(k·2^(−2k)). One can then remove the restriction on the small index at cost O(2^(−2k)). What remains is
```
2 Σ_(j≥1) 2^(−k−j−1) (1−y·2^(−j))
  = 2^(−k) (1−y/3).
```
The uniform positive lower tail of order 1/x implies infinite expectation.

## Why the finite mean grows on a different scale

The mean gap telescopes to the entire score range divided by N−1, N=binom(2m−1,m−1). At the first address s=1 0^m 1^(m−1), the palindrome is 1 0^m 1^(2m−2) 0^m 1. In the [Horner score recurrence](https://github.com/eliottcassidy2000/math/blob/0957ebf16a6f92d330282a0883c37604a2a08eaa/research/chord-palindrome-pruning-binomial-rank-screen.md#exact-edge-counts-and-output-sensitive-listing), the normalized prefix integer before any zero in the second zero block is 1/2+O(2^(−m)); the corresponding prefix powers sum to 2^(4m−1)(1−2^(−m)). The leading block and the extra preceding-bit terms are negligible. Thus its total score is asymptotic to 2^(4m)/4. The last address s=1^m 0^m has palindrome 1^m 0^(2m) 1^m; its last zero occurs at position 3m and its score is O(2^(3m)). Now N∼2^(2m−1)/sqrt(πm), giving the stated normalized mean.

The [fixed-rank chord work](https://github.com/eliottcassidy2000/math/blob/ec424e71f6ec57aef2ee9d86d54ef677788e1456/research/heraclitus-chord-rank-distance-quantiles-budgeted-pruning.md) motivates keeping the adjacent rank as part of the experiment. The archive's [clock versus address](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/same-address-descent/archive-notes.md) keeps the binary pivot type rather than assuming a homogeneous gap rate; [local update versus global read](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/local-update-global-read/archive-notes.md) separates fixed-tail limit convergence from telescoping the full score range; [exact versus noisy reads](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/exact-vs-noisy-traces/archive-notes.md) distinguishes weak convergence from a divergent mean. This gives no nonadjacent pruning optimum or Chan–Pak coverage theorem.

```js
function H(v){
 const s=v+[...v].reverse().join("");let a=0n,prev=0n,total=0n;
 for(const c of s){let bit=BigInt(c);if(bit===0n)total+=a+prev;a=2n*a+bit;prev=bit;}
 return total;
}
function choose(n,k){let v=1n;for(let j=1;j<=k;j++)v=v*BigInt(n-j+1)/BigInt(j);return v;}
function finiteMean(m){
 const low="1"+"0".repeat(m)+"1".repeat(m-1);
 const hi="1".repeat(m)+"0".repeat(m);
 return Number(H(low)-H(hi))/Number((choose(2*m-1,m-1)-1n)*(1n<<BigInt(2*m)));
}
const scale=(u,b)=>2**u+2**b-2**(-u)-2**(-b)+3*2**(-u-b-2);
function lawTail(x,T=75){
 let v=0;
 for(let u=0;u<T;u++)for(let b=0;b<T;b++)v+=2**(-u-b-2)*Math.max(1-x/scale(u,b),0);
 return v;
}
for(const m of [10,25,100,200])console.log(m,finiteMean(m));
for(const y of [1,1.25,1.5,1.75,2])
 console.log(y,2**30*lawTail(y*2**30),1-y/3);
```
