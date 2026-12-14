# The exact log-log distortion is attained by a one-level Ferrers strip

**Proved, for the valuation measurement law.** Let k≥2 distinct rational anchors be observed at every prime where they are integral. Let P be their tape law on one Haar integer and Q the law on independent Haar integers. The [exact leading likelihood constant](https://github.com/eliottcassidy2000/math/blob/ee4ada0154827a4eaa4c6c73acf53e13622b341d/research/hardy_erdos25_shared_valuation_likelihood_loglog_sharp_20261214.md) remains unchanged if the events are restricted to **one-level strips between two finite Ferrers staircases with shared monotone integer scores**. In particular:
```
sup_{E a finite strip, Q(E)≤δ} P(E)
  ~ C_* δ (log log(1/δ))^(k−1).
```
A finite strip here is the difference between L+R≥T and L+R≥T+1, with L an increasing finite score on the first tape and R an increasing finite score on the other k−1 tapes. For two anchors both sets are unions of finite ordered rectangles on the two individual tapes. In all k, the right section is increasing in every other valuation and sections nest as L increases. This is a statement about geometric brackets, not about the specific errors produced by a particular mass-binning algorithm or about logarithmic density at growing arithmetic cutoffs.

## Explicit finite monotone scores

At each generic prime p≤y write x_{ip}=1 if tape i reads positive valuation, and 0 otherwise. Use one base-(k+1) digit per prime and let the digit of the score on tape i be x_{ip}. In the combined score the digit equals Σ_i x_{ip}, with no carrying. Set the target digit to 1 at each prime. Then the event “exactly one positive flag at each prime” is literally the equality L+R=T. Both its enclosing threshold sets are increasing, as each digit read is increasing. This realizes the [all-event likelihood witness](https://github.com/eliottcassidy2000/abstract-structures/blob/bfe9068c2926fc279780883a34a91c67a046ad88/abstract-concepts/erdos25-overlapping-anchor-sharp-likelihood.md) as an adjacent-score bracket, not just an arbitrary event.

Include each exceptional prime by choosing one maximizing finite local valuation atom, as guaranteed by the digit-try calculation in the cited exact constant. Conditions v=e are pairs of monotone bits 1_{v≥e}=1, 1_{v≥e+1}=0 (for e=0 only the second is needed). Append separate digit positions for these finitely many tests with their specified targets. They do not mix with the generic prime digits. All score superlevels are finite unions of intersections of elementary positive threshold cylinders: expand the finite upward-closed Boolean condition into its minimal satisfying conjunctions. Thus the scores use the same divisibility information as finite anchored marginal unions.

## Tune every sufficiently small mass without losing the shape

Write E_y for the resulting head equality, and a_y=Q(E_y). Its head likelihood is constant equal to the product of local maxima. The unrestricted tail has mean one and the prime number theorem gives log(1/a_y)∼y. For target δ choose the last generic prime y before the next factor would make a_y<δ. The next factor changes log(1/a_y) by O(log y), using Bertrand and the fixed exceptional exclusions. Hence log y∼log log(1/δ).

Let ρ=δ/a_y≤1. If ρ=1 keep the whole head equality. Otherwise take a finite bank of generic primes all much larger than y and 1/ρ², and let G be the event that the *first* tape has at least one positive flag there. Its probability is 1−∏_p(1−1/p), the same under both laws. Because the prime reciprocal sum diverges, adding primes gets arbitrarily close below ρ (stop before crossing; all increments can be made arbitrarily small relative to ρ). Independence over primes makes this gate independent of the entire head under both laws. Add a bonus greater than the total old score range to L when G holds and increase T by the bonus. The event is still a single finite increasing-score strip and is precisely E_y∩G. Its Q mass is (1−o(1))δ and it has unchanged head likelihood ratio. The construction uses no arbitrary measurable slicing.

Mertens' product yields
```
C_* = exp((k−1)γ) ∏_{p exceptional} [B_p(1−1/p)^(k−1)],
```
where B_p is the local maximum. The all-event theorem supplies the matching upper bound; the construction above gives the same leading constant in this restricted class.

## Size of the bracket and scope

If N good primes are used, the left score assumes at most O(2^N) levels, including the finite exceptional flags and the single tail gate. For the ungated generic head every one of the 2^N left flag patterns has a distinct, nonempty right section: the remaining tapes must provide its pointwise complementary total (realize the complement using any one of the remaining tapes). Thus any common left score defining this strip needs at least 2^N levels. By log(1/δ)∼y and N∼y/log y, even the sharp example needs only δ^(−o(1)) levels, far fewer than the reciprocal error scale. The increasing-only and decreasing-only improvements cannot apply to every strip. For the [shared-prefix reference](https://github.com/eliottcassidy2000/math/blob/3b31a91439610eb3bd891ff1c488c39c6fcb45e1/research/erdos25_shared_prefix_likelihood_and_timed_collision_transfer_20261214.md), all the generic zero-depth primes used here still have the same split law, so splitting only after collision prefixes does not remove the generic log-log factor. No asserted sharp constant for the re-marked exceptional factors is needed.

The [previous collision threshold](https://github.com/eliottcassidy2000/abstract-structures/blob/41bb2a24c430071a2dfe61694f3138a6546e9cf8/abstract-concepts/erdos25-profinite-ferrers-collision-threshold.md) concerns absolute continuity, and this is a finite-strip sharpness result within the continuous regime. It neither shows that a given approximation procedure produces extremal strips nor proves or disproves Erdős #25. For the product asymptotic see [Mertens' original paper](https://geodesic.mathdoc.fr/item/JRAM_1874__78/) and the [explicit product and reciprocal-prime estimates stated in Lichtman's dissection](https://math.colgate.edu/~integers/graham17/graham17.pdf#page=1).

## Exact finite encoding replay

Checks 228,556 generic flag patterns and 457,112 guarded encodings.

```js
let flags=0,guards=0;
for(let k=2;k<=5;k++)for(let n=1;n<=Math.floor(17/k);n++){
 const inc=Array.from({length:n},(_,j)=>(k+1)**j);
 const target=inc.reduce((a,b)=>a+b,0);
 for(let bits=0;bits<2**(k*n);bits++){
  let left=0,right=0,exact=true;
  for(let p=0;p<n;p++){
   let c=0;
   for(let a=0;a<k;a++){
    const b=(bits>>(k*p+a))&1;c+=b;
    if(a===0)left+=b*inc[p];else right+=b*inc[p];
   }
   exact&&=c===1;
  }
  const d=left+right;
  if((d>=target&&d<target+1)!==exact)throw Error('digit collision');
  for(let g=0;g<=1;g++){
   const U=d+g*(k*target+1), W=target+k*target+1;
   if((U>=W&&U<W+1)!==(exact&&g===1))throw Error('guard');
   guards++;
  }
  flags++;
 }
}
console.log({flags,guards});
```
