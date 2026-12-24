# Frozen odd-power anchors: exact collision classification, and no triple class away from powers of three

Extends the [3-free power partition](https://github.com/eliottcassidy2000/each-problem/commit/0dedaded324e1cfe6a502d6b6801082b41b67da4) and the change-of-anchor observation that powers 25 and 27 coalesce in a late-word representation at center 5. Here a *slope collision* means the ratio of odd-power derivatives at a nonzero odd anchor a is an integral power of 3 or its reciprocal. It is a necessary and sufficient arithmetic equivalence for membership in the same adjusted-slope class; actual late-word coalescence still uses the appropriate pair-law hypotheses after linearization and centering. No physical orbit meeting is inferred.

Write |a|=3^e A with A positive odd and coprime to 3, and take odd positive exponents p<m, d=m-p. The ratio of derivatives is (m/p)*a^d. Subsequent odd counts multiply this by powers of 3, so they cannot alter class membership.

## Exact arithmetic criterion

If A=1, slope classes are exactly the 3-free parts of the exponents. If A>1 (hence A>=5), the slope ratio is a power of 3 iff

    p=g A^d, m=g 3^k, where g=gcd(p,m) is odd and k>=1,
    3^k-A^d=t>0, t|d, g=d/t.

Indeed m/p in lowest terms must cancel the A^d factor, leaving only powers of three. Since m>p the reduced numerator must exceed the reduced denominator A^d and be a positive power of 3. Conversely this construction gives exactly the required derivative ratio, including any omitted power of 3 in the anchor.

There is a strong universal consequence. If k were even, 3^k and A^d would be perfect squares; their positive difference is at least 2*A^(d/2)+1>d, impossible. Hence k is odd. Since d is even and A odd and prime to 3, t=3^k-A^d is 2 mod8 and 2 mod3, thus t=2 mod24. As g is odd, d=2 mod4.

**Every nontrivial class at an odd anchor with A>1 has at most two exponents.** Any three odd exponents include two with the same residue modulo4; their difference cannot be 2 modulo4. Moreover the partner, if present, is in the opposite odd residue class mod4.

For a bank 1<=p,m<=N, p>=A^d implies d<=log_A N. At any fixed admissible d there is at most one k, since two powers of three larger than A^d are more than d apart. In fact take just the smallest power of three strictly exceeding A^d, and test whether its difference divides d and gives m<=N. Thus there are at most floor((log_A N+2)/4) distinct pairs, and all other exponent classes are singleton. This is an all-N logarithmic bound on the possible collision pairs, not merely a small table.

## Complete finite check through one million exponents, over every odd anchor

Only A<=sqrt(N) can matter since d>=2. Loop over all odd A in [5,1000] coprime to 3, and d=2,6,10,... with A^d<=N. For each test the smallest 3^k>A^d. There are 334 tests, and the sole pair through N=1,000,000 is A=5, d=2, k=3, p=25,m=27. Hence among *all* odd anchors not pure powers of three (positive or negative), through that exponent ceiling only anchors with |a|=5*3^e allow a non-singleton class, and only the pair {25,27}. This finite result is not a claim that no larger pair exists.

```js
const N=1000000n;let out=[],checks=0;
for(let a=5;a*a<=Number(N);a+=2){
 if(a%3===0)continue;
 for(let d=2,aa=BigInt(a)**2n;aa<=N;d+=4,aa*=BigInt(a)**4n){
  let q=1n,k=0;while(q<=aa){q*=3n;k++}
  let t=q-aa;
  if(BigInt(d)%t===0n){let g=BigInt(d)/t,p=g*aa,m=g*q;
   if(m<=N)out.push([a,d,k,String(p),String(m)])}
  checks++;
 }
}
if(checks!==334||JSON.stringify(out)!=='[[5,2,3,"25","27"]]')throw Error("census");
```

## Cross-lane reading

[Modular universality versus exact attainment](https://github.com/eliottcassidy2000/math/commit/cd2be2de34ac23d8435848b09ad6ff0871e46eb0) tracks prime-exponent registers; [signed order law](https://github.com/eliottcassidy2000/math/blob/7aa86d85a019c1b5744e217af7c38e608234b470/05-knowledge/results/collatz_procgen_20260922_order_laws.md) separates the unchanged odd sign and the exponent valuation; [local lift register](https://github.com/eliottcassidy2000/math/blob/7aa86d85a019c1b5744e217af7c38e608234b470/05-knowledge/results/fermat_wieferich_order_20261014e.md) keeps the actual primary condition instead of treating equal cardinality as equality. The resulting arithmetic class equation is a close-exponential Diophantine problem 3^k-A^d=t|d, with t=2 mod24 and d=2 mod4. In particular the familiar 25 versus27 is a true collision of two powers, not an unproved Catalan analogy. The true late-word versus actual-site distinction remains governed by the pinned [Plasma pair theorem](https://github.com/plasma-ai/collatz/blob/356812b5f350b4c518d42897b2b8d17495ff7754/paper/parts/p07_machinery/two_paths_common_bits.tex#L124-L155).

Next: study the close-exponential criterion beyond the finite cutoff; do not infer an all-exponent classification or actual Collatz descent.
