# A minimum-support blind trade on the actual 255255 wheel cut

The [proper-CRT-margin counterexample](https://github.com/eliottcassidy2000/math/blob/4dd774611c0b89c342007abcd00ab46bfb6f84ab/research/gilbreath-full-conductor-blind-spot-in-proper-wheel-margins.md) gives histograms on either side of the required cut. Its final one-count ambiguity is as small as possible in a strong sense: just 32 units of mass need to move, and no nontrivial proper-margin-blind change can move less. This complements [direct interval certificates](https://github.com/eliottcassidy2000/math/blob/9adaa6b7600b5e8833e26b2fba81ca56e2eeade7/research/weil-gilbreath-overlapping-arc-reports-exact-tariff.md).

**General lemma.** On a product of k nonempty finite sets let a nonzero real array have zero sum on each coordinate line. Then at least 2^k entries are nonzero. Equality holds exactly for a nonzero scalar times a product of k differences of two coordinate point masses. For an integer array its total positive mass is at least 2^(k−1), with equality exactly for unit-amplitude products of that form.

Take slices along the final coordinate. Each nonzero slice has zero lines along the other coordinates, so by induction its support is at least 2^(k−1). There must be two nonzero slices since their sum is zero. Equality in the support bound forces just two, and they are negatives of each other; apply the induction equality case. For the integer claim, absolute values of nonzero entries are at least one and sum to twice the positive mass. The base case is one zero-sum vector. The argument also shows that within support size 2^k no more complicated trade can be hidden behind a different residue pairing.

**Exact endpoint witness.** For the marked set A and threshold of the earlier note, use residues 1 and 2 independently at all six primes of 255255 and sign by the parity of the number of 2s. Among these 64 residues, 17 positive and 16 negative signs lie in A; hence this trade changes the cut by exactly 1. (The replay below is all that is needed to verify the difference.) Use this specific cube for the extra 2098 in the earlier construction, and 2097 in the smaller one. Because the baseline there is positive by millions per unit, both arrays remain nonnegative and the common endpoints may be fixed. The two histograms differ on exactly 64 residues, each by ±1. Thus rejecting one but not the other requires distinguishing a change of only 32 moved occurrences among 345744867380. No claim is made that either histogram is realized by an actual prime window.

```js
const W=255255, ps=[3,5,7,11,13,17];
const h=[0,0], inside=[0,0];
for(let u=0;u<W;u++) {
  const t=ps.map(p=>u%p);
  if(t.some(z=>z!==1&&z!==2))continue;
  const b=t.filter(z=>z===2).length%2;
  h[b]++;
  if((u-5141+W)%W>=127627)inside[b]++;
}
if(h[0]!==32||h[1]!==32||inside[0]-inside[1]!==1)throw Error("cut");
```

The [3^d universal-report theorem](https://github.com/eliottcassidy2000/math/blob/d5ed7c09e6ae95a9af12664624e679d48c4ef08e/research/nine-clock-universal-partner-pooling.md) and [XOR-circuit pooling](https://github.com/eliottcassidy2000/math/blob/a3f86c5b54e5fcc719b5e3ac84372fa840a7b65e/research/reconnection-rotating-binary-circuit-exact-tv.md) are related but different: this trade prices the support of a signed change in an integer histogram, not the size of a decoder alphabet or a probabilistic likelihood. The one-unit cut difference still needs a full-conductor or direct marked-interval input from the primes.
