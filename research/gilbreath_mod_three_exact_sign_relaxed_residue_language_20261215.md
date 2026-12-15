# A sign-free small-modulus obstruction for Gilbreath runs

The [growing-modulus sieve](https://github.com/eliottcassidy2000/math/blob/58ce88803a2cdec19923ac3db6775edb88d0ad9f/research/gilbreath_adaptive_modular_run_depth_dependent_three_at_row_zero_20261215.md) does not reach 3. The [conditional pivot model](https://github.com/eliottcassidy2000/math/blob/0e0bb6a653c2f403cb8ecfc8d82ba06567604ebe/research/gilbreath_small_modulus_run_residue_entropy_and_exact_laws.md) gets a much stronger rate by conditioning on actual gap shapes. Here is a weaker but **deterministic** obstruction that needs no knowledge of signs, and an exact count of what remains if signs may vary. It has a consequence under a hypothesis on the prime residue word alone, with no conditional assumption involving gap magnitudes.

## Zero-patch rigidity, for any modulus

Take a full row-d run of m≥1 consecutive cells and its prime hull of n=m+d+1 sites. Suppose the whole bottom run is zero mod q. The entire supporting row d−1 is then constant mod q (not just constant in absolute value), since any difference giving 0 makes its parents equal. If the initial gap row contains d consecutive zero entries anywhere in the hull, their forward triangle supplies a zero in each supporting row down to d−1. The constant at the top of this reverse argument must therefore be zero. Repeat upwards: every supporting entry in every row, including all the initial gaps, is zero modulo q. Thus one cannot have a zero run containing both a sizeable zero-valued core and a single marked gap that is not zero modulo q. This implication uses no assumption on primality. For n consecutive odd primes and q odd, it applies equally to gaps or half-gaps.

## Exactly what sign freedom can do modulo three

Assume every prime residue in the hull is a unit modulo 3, so the prime residue word uses the two symbols 1 and 2. This excludes the prime 3 itself. For d=1, an all-zero fold is possible exactly for a constant word: a first-fold entry is zero iff its two initial gap residues agree, and consecutive nonzero gap residues are opposite (a nonzero gap switches the prime's unit residue). Equivalently the first folded row's *nonzero flags* are the OR of adjacent initial nonzero flags.

For d≥2, the list of unit residue words whose bottom run can be all zero **on some positive integer gap tape** is exactly:
- the two constant words;
- words having **no monochromatic block of d+1 consecutive prime sites**.

For a bottom run with one prescribed nonzero residue on every cell, at any d≥1 the exact sign-relaxed condition is no monochromatic block of d+2 prime sites. The two nonzero choices have the same condition.

**Necessity.** For zero runs use the rigidity result: d+1 equal prime residues supply d zero gaps. If the whole word is not constant, the reverse conclusion is impossible. For nonzero runs, a block of d+2 equal prime residues supplies d+1 consecutive zero gaps, which force one zero bottom entry regardless of signs.

**Sufficiency in the sign-relaxed model.** From the first folded row onward, at every nonzero entry one may choose either sign independently when forming that entry (the choice affects its value only, not its zero flag). In each consecutive run of nonzero entries assign residues alternately 1 and 2. Then every next nonzero flag is the OR of its two parents' flags; across a zero/nonzero transition the output is automatically nonzero. Iterate this maximal OR growth. For a bottom nonzero run this works all the way, and then set the final signs to the requested nonzero residue. For a bottom zero run with no block of d+1 equal prime residues, it makes the supporting row d−1 entirely nonzero. Set all its signs to the same unit instead of alternating at that last input layer; the next differences are all zero. This last choice is why d≥2 is needed. Constant words already give zero without choices.

**Integer tapes, and the gap to actual primes.** Every specified finite array of signs of strict absolute differences is realizable on a positive tape: invert from a positive bottom, solving each previous row by signed successive increments and adding a large enough common offset for strict positivity. Scale the constructed initial gaps so that every intermediate comparison has arbitrarily large strict margin. Then choose an integer gap of the required residue modulo 3 within bounded distance of each gap; the signs are unchanged because the finite fold is continuous. This realizes the modular assignments above, not just a Boolean relaxation with mutually inconsistent local choices. One can even require every gap be a multiple of the product of primes ≤n other than 3 before that rounding (use CRT and increase the starting scale). The resulting n-offset pattern is admissible at every prime, but this is **not** a theorem that it is realized as an actual consecutive-prime block.

## Counting the obstruction without conditioning on shape

For n=m+d+1 and d≥2, the number of admissible words for a zero run is 2+2 C_d(n), with C_d(n) the number of compositions of n using parts in {1,…,d}. Each composition is the alternating list of monochromatic run lengths, and the leading unit residue has two choices. For d=1 there are exactly two words. Hence in the toy model of independent uniform mod-3 unit words, even granting **arbitrary dependence** of the signs on those words, the probability of a zero run is at most (2+2C_d(n))/2^n. At d=2 this has exponential rate log(2/φ), not the stronger rate that uses a fixed-chamber entropy hypothesis.

More generally, on any sequential residue law in which each conditional unit-residue probability is between ε and 1−ε **given only the earlier residues**, the chance of a depth-d zero run is at most
```
(1−ε)^(n−1) + (1−ε^d)^floor(n/(d+1))       (d≥2).
```
The first term bounds a constant word. In each disjoint block of length d+1, conditional on the past and on its first residue, its remaining d residues all match with probability at least ε^d. Iterating bounds the avoidance of monochromatic blocks. No conditioning on fold signs or raw gap magnitudes was used. For actual consecutive primes this sequential hypothesis is still unproved at the required scale; a uniform statement over all histories would in fact fail, because the [fixed-modulus consecutive-prime construction](https://github.com/eliottcassidy2000/math/blob/b829f3cc4dde9a97c3b1fa2291396730b43195e1/research/gilbreath_strict_bounded_prime_windows_with_arbitrary_fixed_modular_runs.md) gives arbitrarily long constant blocks. A density version would suffice for typical windows, not for the prime-2 prefix.

Replay checks the nondeterministic flag transfer against the closed-form criterion for 14,344 (word, depth) pairs.
```js
console.log((()=>{
let N=0;
for(let n=3;n<=10;n++)for(let bits=0;bits<1<<n;bits++){
 const r=Array.from({length:n},(_,i)=>(bits>>i)&1);
 let s=0;for(let i=0;i<n-2;i++)if(r[i]!==r[i+1]||r[i+1]!==r[i+2])s|=1<<i;let states=new Set([s]);
 for(let d=1;d<=n-2;d++){
  const exact=states.has(0),all=r.every(v=>v===r[0]),allowed=all||(d>=2&&!r.some((v,j)=>j+d<n&&r.slice(j,j+d+1).every(w=>w===v)));
  if(exact!==allowed)throw Error("word");
  N++;const nn=new Set();
  for(const b of states){
   let base=0,free=0;for(let i=0;i<n-d-2;i++){const x=(b>>i)&1,y=(b>>(i+1))&1;if(x!==y)base|=1<<i;if(x&&y)free|=1<<i;}
   for(let x=free;;x=(x-1)&free){nn.add(base|x);if(!x)break;}
  }states=nn;
 }
}
return {N};
})());
```
