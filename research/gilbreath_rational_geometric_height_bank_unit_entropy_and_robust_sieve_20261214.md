# A rational geometric height bank costs one coordinate, even with scattered errors

The [unknown recurrence sieve](https://github.com/eliottcassidy2000/math/blob/084d854e4c570e9288f9ff82556bedbe0210e9da/research/heraclitus_gilbreath_unknown_recurrence_height_sieve_with_outliers_20261214.md) uses 2P reads for rational order P. For order one the two endpoint reads are not independent as bounded integer coordinates. At length at least four the bank has size **linear** in the height cap, even though neither the ratio nor the initial height is prescribed.

## Exact bank at length k

For k≥2 and positive integer cap B, the number of nonnegative integer k-words in [0,B] satisfying x_(j+1)=q x_j for some rational q is exactly
```
  1 + 2B + 2 Σ_{2≤R≤B^(1/(k−1))} φ(R) floor(B/R^(k−1)).
```
The all-zero word contributes 1, and q=0 and q=1 give B positive-initial words each. In every other nonzero case write q=a/b with a,b distinct coprime positive integers. Integrality at the last position forces b^(k−1) to divide x_0, so the word is t·(b^(k−1), a b^(k−2), …, a^(k−1)) with positive integral t. Its maximum is tR^(k−1), R=max(a,b). There are exactly 2φ(R) choices at each R≥2.

Thus for k≥4 the bank is Θ_k(B) since Σ_R R/R^(k−1) converges. In fact it is 2[ζ(k−2)/ζ(k−1)] B + O_k(B^(2/(k−1))) by totient summation (use φ(n)=n Σ_{a|n} μ(a)/a and absolute convergence), truncating the sum at R=B^(1/(k−1)). For k=3 the same count is O(B log(2B)); no unbounded denominator has to appear as a separate free coordinate.

## Arbitrary scattered outliers

Suppose at most e entries of a k-word are changed relative to a rational geometric sequence, with latent signs or integer bounds not assumed at the changed locations. If k−e≥4, the observed bank has O_(k,e)(B^(e+1)) elements. Fix the error set and take the first and last good indices, separated by ℓ≥3. If both known heights are positive, write the absolute ratio as a/b. The extreme good reads are necessarily (t b^ℓ,t a^ℓ) for an integer t≥1; an arbitrary fixed span ℓ≥3 has O_k(B) such endpoint pairs by the same max-power count. There are at most two possible signs of the ratio, and the nonzero ratio and either endpoint determine every latent entry, backwards as well as forwards. If one good height is zero, a nonzero ratio forces the entire sequence to be zero; a zero ratio permits only a possibly nonzero very first entry. These cases add O(B) possibilities. Keeping the e observed errors costs B^e, without needing any long *consecutive* clean subinterval.

If all good heights must be positive multiples of m, the two endpoints force m|t since gcd(a^ℓ,b^ℓ)=1. The full bank is then O_(k,e)(B^(e+1)/m), uniformly for m≥1, with an empty bank when B<m. This extra modulus saving applies to the structured bank, not to arbitrary divisible words.

## Actual-prime consequences at fixed depth

Use the [low-dimensional overlapping-cone output sieve](https://github.com/eliottcassidy2000/math/blob/cba295573c2aff4eceff6819483dafa3c42966e4/research/gilbreath_actual_prime_fixed_depth_low_dimension_output_sieve.md). Fix d≥1, k, e and ε>0, with k−e≥4. For H between X^ε and X and full cones in that physical window near X, the start count relative to H/log X is
```
   ≪ (log X)^(−(k−e−1)/(d+e+2)).
```
If the good heights are positive multiples of m, replace the right side by [m (log X)^(k−e−1)]^(−1/(d+e+2)). Constants are independent of the ratio, its rational height, the positions of the errors, and m. In the clean case this improves the general order-one exponent (k−2)/(d+3) to (k−1)/(d+2) for k≥4, because integer geometry compresses the bank more than rational recurrence identifiability alone.

There is also a clean affine version: x_(j+1)=q x_j+c with unknown rational q,c has signed geometric first differences. The signed count at length ≥4 is O(B) by the same power count, allowing an overall initial sign, a ratio sign, and the zero/transient cases. Including one initial height gives an O(B²) affine bank for k≥5 and the fraction-scale (log X)^(−(k−2)/(d+3)). Neither estimate controls unrestricted parity or small-modulus runs at growing depth.

## Growing-depth corollary from the dimension-uniform sieve

The [dimension-uniform overlapping-cone sieve](https://github.com/eliottcassidy2000/math/blob/2ac63987009541eadd2978bb6f1dd7490bcddeeb/research/gilbreath_growing_depth_and_run_dimension_uniform_prime_sieve_20261214.md) gives a genuinely growing regime. Write J=log log X, r for the output length and K=d+r+1 for the prime-cone size. Suppose K≤J, r−e≥4, and q=r−e−1≥K/3. Uniformly in these parameters the start count relative to H/log X is
```
  ≪_ε K (log X)^(−1/10) + exp(−c q J)/m,
```
where c>0 is absolute for sufficiently large X depending on ε. Use m=1 without a divisibility restriction. This is a count of rare structured starts, not a longest-run bound.

Indeed the choice of error set contributes at most 2^r; the endpoint-power sum for ℓ≥3 is bounded by the same convergent Σ 1/R² for all spans. Thus for B≥1 the output bank has size at most exp(O(r)) B^(e+1)/m, with the good-positive-multiple restriction when m>1. Insert it in the uniform sieve with L=(log X)^(1/10), B=ceil(L log X). After absorbing ceil and bank constants the exponent of its second term, before the m factor, is
```
  −qJ + (d+e+1)J/10 + (log 2)dr + O_ε(K log(2J)).
```
Since d+e+1≤K≤3q and dr≤K²/4≤3qJ/4, this is at most −[1−3/10−3(log 2)/4−o(1)]qJ. The bracket is positive. This allows d,e,r all to grow under the stated inequalities. Unlike a low-cardinality height alphabet, a geometric block can have a different height at every position; the small exact bank follows instead from divisibility between its endpoints.

## Exact count replay
```js
const gcd=(a,b)=>b?gcd(b,a%b):a;
const phi=n=>Array.from({length:n},(_,i)=>i+1).filter(i=>gcd(i,n)===1).length;
const pow=(a,k)=>a**k;
function bank(B,k){
 let cnt=1;
 for(let x=1;x<=B;x++)for(let y=0;y<=B;y++){
  const g=gcd(x,y),a=y/g,b=x/g;
  let u=x,valid=true;
  for(let j=1;j<k;j++){if((u*a)%b){valid=false;break}u=u*a/b;if(u>B){valid=false;break}}
  if(valid)cnt++;
 }
 return cnt;
}
for(let B=1;B<=65;B++)for(let k=2;k<=9;k++){
 let formula=1+2*B;
 for(let R=2;pow(R,k-1)<=B;R++)formula+=2*phi(R)*Math.floor(B/pow(R,k-1));
 if(bank(B,k)!==formula)throw Error([B,k,formula,bank(B,k)]);
}
console.log(65*8);
```
