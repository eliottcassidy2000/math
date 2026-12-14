# Signed singleton stars: exactly which sign choices preserve the full denominator

The [equal-signed star median](https://github.com/eliottcassidy2000/math/blob/b10a385d9553e03c03a6068e420c0b4cf2399fd4/research/mixed_prime_full_denominator_linear_sum_star_cost_20261214.md) and [independent seven-sheet optimization](https://github.com/eliottcassidy2000/math/blob/9596273ce66dae51264950d0f05c06fb1c488a34/research/mixed_prime_singleton_star_parity_constrained_weighted_median_20261214.md) leave open what happens if each individual shift chooses its sign. Here the full denominator is achievable for some integer center **if and only if neither sign class is a singleton**. Empty sign classes are allowed. Moreover, for the first seven primes, the minimum remains 51+9/64 even after admitting every sign pattern; the best strictly mixed sign pattern costs 52+57/64.

## Exact cost as a difference histogram

Work in stripped parity coordinates. Allow the base cube weight c∈Z and one individually shifted cube per sheet with weights σ_i p_i, σ_i∈{−1,+1}. For a subset S of binary coordinates equal to one, put a=max of the positive weights present and b=max of the magnitudes of the negative weights present, with empty maximum zero. Write u=Σ_{i∈S}σ_i p_i and h=−u−b+a. Each axis through an active shift has two adjacent pairs; its sitewise prefix price is |c+u−σ_i p_i|+p_i. Taking the maximum gives

    max(c+u+2b, −c−u+2a) = a+b+|c−h|.

This also handles S empty and axes with no active shift. Exterior sites contribute exactly half the sum P of the primes after normalization. Thus, writing N=2^s, the raw integer cost is

    R(c)=NP/2 + Σ_S(a+b) + Σ_S |c−h|.

The signed height h is the unsigned residual (sum minus maximum) of the negative subset minus the unsigned residual of the positive subset. The height histogram is consequently the Laurent product G₋(x) G₊(x⁻¹), where G_J counts residual heights of *all* subsets of the sign class J.

## Why one isolated sign kills the top denominator

Assume s≥2. The full reduced denominator 2^(s−1) is equivalent to R(c)≡2 mod4. We have

    R(c+1)−R(c)=2·#{S : h≤c}−N.

Since N is divisible by four, the residue modulo four can change precisely at odd cumulative height counts. For at least one such change it is necessary and sufficient that the height histogram be nonzero modulo two. There is no hidden permanent 2 mod4 offset: for sufficiently large positive c, the formula reduces to c+P₊+2E[b], where P₊ is the sum of positive primes and E[b] is the mean maximum on the negative class. If the positive class is nonempty, 2E[b] has denominator dividing 2^(|−|−1) (or is zero for empty negative class), so R(c) is divisible by four. If the positive class is empty, take sufficiently large negative c instead. Thus when the histogram is even the full denominator is impossible everywhere, and when it is odd a toggle from the tail baseline supplies some integer center with full denominator.

Over F₂ the Laurent polynomial ring is an integral domain. The residual polynomial for an empty sign class is 1, and for a singleton it is 2. For a class of size at least two, the top exponent is the sum of all members except its largest; it comes from the full subset uniquely, so the polynomial is nonzero. This proves the equivalence. In particular, no mixed-sign singleton star on exactly three sheets attains a quarter. With one isolated opposite sign its cost is more concretely the unsigned family on the remaining sheets plus the price of that lone prime, since its residual is identically zero and its mean maximum is half its weight.

## Exact finite check across all seven-sheet sign patterns

For p=(2,3,5,7,11,13,17), scan all sign masks with the last bit fixed by global sign, form a height histogram, and walk R by its first differences. It suffices to scan −P≤c≤P: all heights lie in that interval, and outside it the raw cost increases away from the interval and retains its mod-four class. The sign mask 0 has minimum raw 6546 at c=−14. The best nonzero sign mask is 3 (the two primes 2,3 opposite to the rest), with c=−12 and raw 6770, or 52+57/64. The normalized global sign sends c and all shift signs to their negatives.

```js
const p=[2,3,5,7,11,13,17], P=58, N=128;
let best=[Infinity], mixed=[Infinity];
for(let mask=0;mask<N/2;mask++){
 let H=Array(2*P+1).fill(0), M=0;
 for(let S=0;S<N;S++){
  let a=0,b=0,u=0;
  for(let i=0;i<p.length;i++)if(S>>i&1){
   if(mask>>i&1){u-=p[i];b=p[i];}
   else {u+=p[i];a=p[i];}
  }
  M+=a+b; H[P-u-b+a]++;
 }
 let d=H.reduce((t,n,j)=>t+j*n,0), cum=0;
 for(let j=0;j<H.length;j++){
  const R=N*P/2+M+d;
  if(R%4===2){
   if(R<best[0])best=[R,mask,j-P];
   if(mask&&R<mixed[0])mixed=[R,mask,j-P];
  }
  cum+=H[j]; d+=2*cum-N;
 }
}
if(best.join()!=="6546,0,-14"||mixed.join()!=="6770,3,-12")throw Error([best,mixed]);
```

This optimizes all signs and every integer center *in this family*. It neither assumes nor proves that general trades have the same first denominator-64 threshold.
