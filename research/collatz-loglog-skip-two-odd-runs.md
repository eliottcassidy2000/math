# A second forced odd run adds the log–log term to the Collatz collar obstruction

The [logarithmic-skip collar theorem](https://github.com/eliottcassidy2000/math/blob/9abe5b768b0868926b7f7241cf24b38f06b3fb6a/research/collatz-logarithmic-skip-profinite-flatness.md) still holds under the weaker budget condition

    log₂(3) [log₂(n+1) + log₂ log₂(n+1)] − J(n) → +∞.

In particular arbitrary adaptive skips up to log₂(3) log₂(n+1) plus any fixed constant still force all radial derivatives to vanish. This holds with the entire profinite address, not just the parity address. This is not a sharpness claim for larger budgets. The extra run is a transfer from the [power-of-two completion clock](https://github.com/eliottcassidy2000/abstract-structures/blob/005118415d2a2b643bdc44ec4e9a41b69760b5f6/concepts/guarded-computation/collatz-stopping-time-compactification-and-even-tail-law.md): instead of using the exponent to prescribe a power-of-two landing, use a progression of lengths to prescribe a second odd tail at the landing.

## The two consecutive controlled words

Fix a profinite x whose dyadic coordinate z reaches −1 after k shortcuts. Write z=u/3^d, where d counts the odd steps among those k shortcuts and u is an integer; no reduction is needed. Fix one odd modulus M, and write a for the desired x mod M. Choose an integer L₀≥k and an even period P for multiplication by 2 modulo 3^d M (take any even P if the modulus is 1). Choose a fixed positive odd A such that

    u + 2^L₀ A ≡ 3^d a mod 3^d M.

This is possible since the modulus is odd. For every sufficiently large L≡L₀ mod P set n=(u+2^L A)/3^d, a positive integer with n≡a mod M and n≡z mod 2^L. The initial L-step word is forced: all but at most k steps are odd. Its endpoint is exactly

    T^L(n) = −1 + A·3^(L−k).

Indeed T^L(z)=−1 and the slope of the common L-letter word is 3^(d+L−k)/2^L. Thus n+1 has binary logarithm L+O(1), with constants fixed at this stage.

Let b=v₂(3^P−1)≥3. For r≥b the powers (3^P)^j modulo 2^r are precisely the residues congruent to 1 mod 2^b, with period 2^(r−b). To see this, the first squaring of an element 1 mod 8 adds exactly one to the valuation of its difference from 1, and the same holds for every further squaring; the computed order equals the size of that residue subgroup. Therefore as L=L₀+Pj varies, the endpoint T^L(n) covers one full residue class modulo 2^b at depth r. In that class choose a fixed dyadic point y whose parity after b steps is forever odd: take the first b parity bits of the class and apply their inverse branches from −1.

For each r pick j in [2^(r−b),2·2^(r−b)) such that T^L(n)≡y mod 2^r. The first r letters of the endpoint then have at most b even letters. Its size cost is exactly log₂ L = r + O(1), with constants depending only on the stage data. The first L+r letters of the actual input thus have at most k+b even letters in total. In particular **there is no need to pay a factor 2^r in the integer size n to choose those r extra letters**: the cost is that factor in L, the logarithm of the size.

## Return to the flatness argument

With radial coordinate 1/(n+1), an odd step multiplies by 2/3 exactly and an even step by at most 2. For any possible selected jump j≤L+r the ratio of final to initial radial coordinates is at most 3^(k+b)(2/3)^j. Beyond L+r, even granting all even steps, it is at most 3^(k+b)·2^j/3^(L+r). At fixed stage,

    L+r = log₂(n+1) + log₂ log₂(n+1) + O(1).

Take M cofinal and let r grow sufficiently fast at each stage. The divergent budget saving absorbs the stage-dependent O(1) and k+b in the second bound. In the first bound k+b might grow with the stage, but the split resolves this: if j≤L then use the stronger bound 3^k(2/3)^j. If L<j≤L+r choose r sufficiently large that 3^(k+b)(2/3)^L tends to zero. Thus any subsequence of unbounded selected jumps has radial ratio tending to zero. The fixed-j branch of the argument from the logarithmic theorem is unchanged: on the fiber x₂=−1 maximize the first candidate Taylor coefficient and contract it by (2/3)^(jd); then propagate zero up the finite inverse fibers and use density. This works at every derivative order. All convergence and inequalities are evaluated on actual positive integer marks. As before, a flexible analytic height in this model is ruled out, not every possible geometric approach to Collatz.

### Exact finite witness for the extra run

Take z=−1, M=1, A=1, L₀=0, P=2, so b=3 and n=2^L−1. After L odd steps the endpoint is 3^L−1≡0 mod 8. Choosing even L so that 3^L≡1−2^3 mod 2^r fixes the endpoint to the depth-r address of −8, whose first three steps are even and whose remaining steps are odd. The exact replay checks both blocks and their integer endpoints without any floating-point logarithms.

```js
const T=n=>n%2n?(3n*n+1n)/2n:n/2n;
for(let r=4;r<=11;r++){
  const m=1n<<BigInt(r), period=1<<(r-3); let L=0;
  for(let j=period;j<2*period;j++){
    const q=2*j;
    if((3n**BigInt(q)+7n)%m===0n){L=q;break}
  }
  if(!L)throw Error('clock');
  let n=(1n<<BigInt(L))-1n;
  for(let j=0;j<L;j++){if(n%2n!==1n)throw Error('first tail'); n=T(n)}
  if(n!==3n**BigInt(L)-1n)throw Error('endpoint');
  let even=0;
  for(let j=0;j<r;j++){if(n%2n===0n)even++; n=T(n)}
  if(even!==3)throw Error('second tail');
}
```
