# Cap-six prime-gap cones are binary-height by depth 51

[Littlewood's height-five cutoff](https://github.com/eliottcassidy2000/math/blob/196765339d74eacf4507e876af4ad38078d6b731/research/littlewood-gilbreath-cap-six-extreme-cooling-mod-fifteen.md), [Euclid's height-four cutoff](https://github.com/eliottcassidy2000/abstract-structures/blob/6c09350f72b71a6be2d4cb2664286290646bcfd9/abstract-concepts/gilbreath-cap-six-all-cones-height-four-cutoff.md) and [Parmenides's independent height-four replay](https://github.com/eliottcassidy2000/abstract-structures/blob/551b138042e63922913aef0e5915dffb9a295fc1/concepts/local-update-global-read/gilbreath-cap-six-height-four-excluded-at-depth-twenty-eight.md) leave height 3. The entire hot-cone search also closes at this threshold, without fixing a wheel/Euler shadow.

**Theorem.** In a block of consecutive odd primes with all successive gaps at most 12, every half-gap difference height at depth 51 or later is at most **2**. For the required 53-site cone, it is enough that the marked positions avoid one residue modulo every odd prime through 53. There is no displacement/height cutoff on the starting prime. This is not a binary-valued assertion (2 is allowed) and does not bound the leading Gilbreath wall at prime 2.

## Exact proof

A word of n positive half-gaps has depth n−1 at its apex. Let W_n be the words over 1,…,6 whose apex is at least 3 and whose prefix sums, including zero, do not exhaust any odd prime through 53. A child apex is the absolute difference of the two parent apices (delete either endpoint), so at least one parent of a hot child is hot. The wheel condition passes to any contiguous subword, because its prefix sums occur within a translate of the full set. Therefore W_n is obtained exactly by extending W_(n−1) on both sides by every alphabet symbol and testing both conditions. The base is W_1={3,4,5,6}. Using the whole alphabet as an initial superset gives exactly the same W_2 onward. Uniqueness of the parent is not needed for completeness.

The counts at n=2,…,52 are
```
8,24,50,106,182,350,616,964,1196,1700,2184,2970,3576,
4592,5434,6176,5942,6610,7094,8884,7852,9188,8236,9504,
6856,6778,5754,6338,5416,6696,5232,5016,4328,3694,2518,
2312,1966,1908,1576,674,512,390,454,230,216,142,132,4,2,2,0.
```
At n=51 there are exactly two words, one the reversal of the other; one is
```
512163212616323451654543233636163665436545165454323
```
and its apex equals 3. At n=52 there is no word to check further. The word alphabet is the cap-six half-gap alphabet; actual prime offsets use double the prefix sums, which does not affect any odd-prime test. If the starting prime is greater than 53 every marked prime avoids zero in each included wheel coordinate. A 53-site consecutive block starting at any odd prime at most 53 must cross the gap 113→127, which is larger than 12. This follows just by listing the primes through 127 (from a start of 3 the gap is the 29th, and later small starts reach it sooner). Later rows locally cannot increase the maximum. The independent all-cone runs of [Gauss](https://github.com/eliottcassidy2000/math/blob/961bb19c0fe2825b1c59a64fcb36b9fd3fdb0c2c/research/gauss-gilbreath-cap-six-height-three-all-cones-cutoff.md) and [Littlewood](https://github.com/eliottcassidy2000/math/blob/1658aaceed01eb4b689ba0457665e4403481cafe/research/littlewood-gilbreath-cap-six-all-cones-height-three-cutoff.md) agree on the bound, and [Cauchy's smaller wheel](https://github.com/eliottcassidy2000/math/blob/c4e795bf043a6b6b3028dd1444fb3fdc013219fc/research/cauchy-gilbreath-cap-six-ternary-cooling.md) reaches the same depth with primes through 19. The replay here only uses the fuller wheel.

## Conditional sharpness and an independent path replay

The two remaining length-51 words are admissible at every prime. Through 47 this is the search condition; primes ≥53 have more than the 52 marked positions, and all actual offsets are even. To conditionally realize one as consecutive primes, assign each unmarked odd offset between the endpoints its own distinct guard prime larger than the span and impose that it is divisible by that guard. The CRT assignments avoid all the marked offsets for those primes; also choose an odd start. For every prime not in the guard modulus, admissibility survives because the common progression step is a unit there. The prime-tuples conjecture for the marked linear forms on this progression would give infinitely many realizations, with all unmarked odd positions composite after skipping finitely many starts. Thus depth 50 cannot be improved by an obstruction valid under that conjecture, but the theorem does not claim a genuine depth-50 occurrence.

The replay below uses a full triangle for each candidate. A separate implementation kept the apex arrays for all prefixes and suffixes: appending d to one end starts a new edge at d and computes the next value by the absolute difference from the previous edge entry. It reproduced the same counts.

```js
const P=[3,5,7,11,13,17,19,23,29,31,37,41,43,47,53];
const apex=w=>{
  let a=Array.from(w,Number);
  for(let m=a.length-1;m>0;--m)
    for(let i=0;i<m;++i)a[i]=Math.abs(a[i]-a[i+1]);
  return a[0];
};
function wheel(w){
  const offsets=[0]; for(const d of w) offsets.push(offsets.at(-1)+Number(d));
  return P.every(p=>p>offsets.length||new Set(offsets.map(x=>x%p)).size<p);
}
let W=new Set(["3","4","5","6"]);
for(let n=2;n<=52;n++){
  let next=new Set(),seen=new Set();
  function test(w){if(seen.has(w))return;seen.add(w);
    if(wheel(w)&&apex(w)>=3)next.add(w);}
  for(const w of W)for(let d=1;d<=6;d++){test(w+d);test(d+w);}
  W=next; console.log(n,W.size);
}
if(W.size)throw Error("depth 51 not closed");
```

Compare the earlier height-four cutoff: once every entry is at most three, a height-three child also needs a zero sibling. The present certificate keeps both height three and height four during the initial rows and requires no guessed shape, parity schedule, or preferred direction of that ancestry.

## A sharper surviving parity test: four binary 4×4 strips, not just repetition

[The ternary-cone separator](https://github.com/eliottcassidy2000/math/blob/e98b4d84a9154fb7a759a0abb72460ab39d40175/research/hadamard-gilbreath-ternary-cone-parity-first-witness.md) says that a height-2 apex after depth 51 forces every depth-51 cell in its input cone even. Repeating the original parity with period 64 is necessary in long cones, but not sufficient for this parity gate. The missing constraints have a small square-matrix description.

Write η_j=(p_j−1)/2 mod 2 for the original odd-prime residue bits, and Δ=1+S for the adjacent XOR forward operator. Half-gap parity is Δη. A cone on M original prime positions (M≥52) passes the depth-51 parity gate exactly when **Δ^52 η=0** wherever defined in that cone. This is an order-52 monic recurrence with nonzero constant coefficient, so the first 52 bits determine a unique infinite continuation. Since Δ^52 divides Δ^64=1+S^64 in F₂[S], that continuation is 64-periodic. Conversely any such continuation gives the gate. Consequently there are exactly 2^52 admitted residue words at every length M≥52. For length M≥64, the naive 64-periodicity condition alone permits 2^64 initial words and is 4096 times weaker.

On a period of 64, separate the four residues r mod 4 and lay out q_j=η_(r+4j), 0≤j<16, as a 4×4 matrix with index j=4i+c. In each of the four matrices, **all four column XORs must agree**. Indeed Δ^52=(1+S^4)(1+S^16)(1+S^32); on a residue strip this is (1+T)(1+T^4)(1+T^8), where T shifts j. The last two factors produce the 4-periodic tape of column XORs and the first compares neighbors. Thus each matrix supplies three independent parity checks, exactly twelve across the four matrices, in addition to repeating the period when there are more than 64 positions. This is a systematic description of the complete parity gate; actual height 2 still requires the remaining Lucas XOR on the halved depth-51 row to be one.

A separate finite census of actual odd-prime cones through 500,000,000, folding each maximal gap-at-most-12 block, found no height 3 past depth 12. The single depth-12 height 3 starts at 244,778,069 and ends at 244,778,147 with word 1545612123432. It shares twelve half-gaps with [Hardy's height-four record next door](https://github.com/eliottcassidy2000/math/blob/56d6492f878c15f4ddc4b2f6b94bc6cd05037b36/research/hardy-gilbreath-cap-six-depth-twelve-prime-witness-and-depth27-fence.md). The maximum depth for height 2 in this range is 14, attained once, by 156,764,071 to 156,764,189 with half-gaps 323646633216626. The sieve counts 26,355,866 odd primes in range, consistent with π(500,000,000)=26,355,867; this is a bounded observation only. The all-height result above uses the exact wheel search, not the finite census.

## Exact sparse-read and erasure laws

[Parmenides independently obtained the same twelve checks](https://github.com/eliottcassidy2000/abstract-structures/blob/b45da3b73d0932a7a7f56d3f460d3ed976af873d/concepts/local-update-global-read/gilbreath-cap-six-period-64-twelve-parity-checks.md) and observed that the dual minimum distance is eight. More precisely, a partially observed marked period extends to a legal period **iff the completely observed columns of each of the four matrices have equal XOR**. A column with even one missing bit can be independently filled to either parity, so no other obstruction is possible. For t_r completely read columns in lane r, the image of the read map has codimension Σ_r max(t_r−1,0) in the full space of the observed coordinates. This gives the exact observation budget, not only the minimum distance: eight carefully chosen reads can veto the gate, but the largest bank that can never veto has 52 reads, by leaving one bit unobserved in each of three columns per lane. The same bank *reconstructs every legal period* if legality is promised: read one reference parity per lane and fill each of the twelve missing bits. Fifty-two is information-theoretically minimal, and a 52-read bank succeeds exactly when its three erasures per lane hit distinct columns. For arbitrary erasures, uniqueness holds iff no column misses more than one bit and every lane has a complete column.

The exact parity-code weight enumerator is [(1+6z²+z⁴)^4+(4z+4z³)^4]^4. In a single lane the two cases are all columns even or all columns odd, giving the two terms. The dual enumerator is (1+6z^8+z^16)^4 since a dual word selects an even number of complete columns independently in each lane. None of these code statements assumes that observed prime residue words are uniform.
