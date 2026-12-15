# Periodic first-fold signs: a discriminant test for a flat nonzero residue

A run of divisible second differences is a constant first-fold residue. For a nonzero residue, [the mod-three inverse](https://github.com/eliottcassidy2000/math/blob/fc3b3fa49f6dd28862f596a2d6c0635d1ed6e02d/research/gilbreath_mod3_depth_two_three_lane_inverse_sign_language.md) uses majority and three stride lanes. At any odd prime modulus q, a periodic sign constraint gives a different exact observer: shifted quadratic nonresidues in one parameter. This rules out some long actual-prime runs outright, but only in the specified sign class.

Let h_i=(p_(i+1)−p_i)/2. Prescribe |h_(i+1)−h_i|≡λ≠0 mod q and strict signs σ_i∈{−1,1}, repeated with period T. For primes beyond q write r_i=p_i/(2λ) in F_q. Then
```
r_(i+2)−2r_(i+1)+r_i = σ_i,   r_i ≠ 0.
```
A seed is the pair (x,v)=(r_0,r_1−r_0). The same recurrence tests any finite prefix of the repeated signs. The following completely decides which seeds can continue forever **at the residue level**.

## Exact periodic observer

Use the sums C=Σ_(i<T)σ_i, B_j=Σ_(i<j−1)(j−1−i)σ_i, and H=B_T−TC/2 in F_q. At position j+kT with 0≤j<T,
```
r_(j+kT) = x+jv+B_j + k(Tv+B_T+jC) + TC k(k−1)/2.
```
Indeed advancing by one period sends (x,v) to (x+Tv+B_T,v+C); a within-period phase then adds j times the current slope and B_j. Every residue sequence is periodic with period dividing qT, including the linear and constant cases. It therefore suffices to test the qT consecutive input residues.

If TC≠0, define
```
U = (Tv+H)^2 − 2TCx,    Z_j = C²j² + 2HCj − 2TC B_j.
```
The j-th phase is root-free in k exactly when U+Z_j is a **nonzero quadratic nonresidue**. Its discriminant is this expression: the terms linear in both j and v cancel. For each fixed v, x ranges bijectively over U. Hence the exact number of accepted seeds is q times the number of U satisfying these tests, with repeated Z_j counted only once. If there are s distinct offsets, that count of U is q/2^s+O(s√q+s) by expanding the quadratic-character product and applying [Weil's squarefree character sum bound](https://pmc.ncbi.nlm.nih.gov/articles/PMC1079093/); the excluded zero discriminants account for at most s terms. This is a fixed-pattern count in a finite residue model, not an estimate for the prime distribution.

If TC=0, each phase is linear or constant. A seed survives iff Tv+B_T+jC=0 and x+jv+B_j≠0 for every j. When q∤T and C=0, this fixes v=−B_T/T; exactly q−#{jv+B_j:0≤j<T} choices of x survive. For alternating signs T=2 this gives q−2 seeds. When q divides T, any nonzero phase drift forces a zero in that phase.

## Concrete consequences

- **Mixed q-periodic signs cannot persist.** If T=q and both signs occur, C≠0 because q is odd and the sum is strictly between −q and q. The phase drift B_T+jC vanishes at exactly one phase. All other q−1 phases hit zero within the first q periods, so no actual-prime packet with such signs has q² consecutive input primes. Since zeros cannot occur three consecutively (the acceleration is always nonzero), the q−1 forced zero positions in those q² sites need a suffix of length at least (3q−5)/2; thus the first zero interrupts after at most q²−(3q−5)/2 nonzero residues. This is a depth-two restriction with a nonzero common first-fold residue, not a general divisibility bound.
- **One reversal merges phases.** If the template is T−1 plus signs followed by one minus, and 2<T<q, then C=T−2, H=T/2 and Z_j=2Cj(T−j). Opposite phases j and T−j have identical tests; conversely equality of two offsets implies identical or reflected phases because T<q. There are exactly floor(T/2)+1 distinct tests. At T=3 the normalized offsets are {0,4}; the exact number of seeds is q(q−2+χ(−1))/4 for q>3. To count U, sum (1−χ(U))(1−χ(U+4))/4, use the quadratic sum −1 for χ(U(U+4)), and remove the U=−4 contribution (the U=0 contribution already vanishes). Normalizing by 2λ means this count holds for every nonzero common residue λ.
- **Finite exact prefix replay.** Enumerating all 2^q−2 mixed q-sign templates and all nonzero initial residue pairs gives maximum permitted signed first-fold lengths 5,16,33,80,110 at q=3,5,7,11,13. This counts first-fold signs, so a permitted prime-residue prefix has two more terms. At q=3 the maximum 5 does occur on actual primes: 4297,4327,4337,4339,4349,4357,4363 are consecutive. Their first-fold signs are −,−,+,−,− and all five absolute first differences equal 1 mod 3. The repetition is only the observed prefix of a period-three template.

```js
for(const q of [3,5,7,11,13]){
  let best=0;
  for(let w=1;w<(1<<q)-1;w++) for(let x=1;x<q;x++) for(let y=1;y<q;y++){
    let a=x,b=y,k=0;
    for(;k<q*q;k++){
      const s=(w>>(k%q))&1?1:-1,z=(2*b-a+s+2*q)%q;
      if(z===0)break;
      a=b;b=z;
    }
    best=Math.max(best,k);
  }
  console.log(q,best);
}
```
This method makes the need for exact named signs explicit. It gives neither sign independence nor a bound for runs whose signs are not controlled.
