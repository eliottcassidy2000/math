# Cap-six prime-gap cones are binary-height by depth 51

[Littlewood's height-five cutoff](https://github.com/eliottcassidy2000/math/blob/196765339d74eacf4507e876af4ad38078d6b731/research/littlewood-gilbreath-cap-six-extreme-cooling-mod-fifteen.md), [Euclid's height-four cutoff](https://github.com/eliottcassidy2000/abstract-structures/blob/6c09350f72b71a6be2d4cb2664286290646bcfd9/abstract-concepts/gilbreath-cap-six-all-cones-height-four-cutoff.md) and [Parmenides's independent height-four replay](https://github.com/eliottcassidy2000/abstract-structures/blob/551b138042e63922913aef0e5915dffb9a295fc1/concepts/local-update-global-read/gilbreath-cap-six-height-four-excluded-at-depth-twenty-eight.md) leave height 3. The entire hot-cone search also closes at this threshold, without fixing a wheel/Euler shadow.

**Theorem.** In a block of primes all greater than 53 with all successive gaps at most 12, every half-gap difference height at depth 51 or later is at most **2**. For the required 53-site cone, it is enough that the marked positions avoid one residue modulo every odd prime through 53. There is no displacement/height cutoff on the starting prime. This is not a binary-valued assertion (2 is allowed) and does not bound the leading Gilbreath wall at prime 2.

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
and its apex equals 3. At n=52 there is no word to check further. The word alphabet is the cap-six half-gap alphabet; actual prime offsets use double the prefix sums, which does not affect any odd-prime test. If the starting prime is greater than 53 every marked prime avoids zero in each included wheel coordinate. Later rows locally cannot increase the maximum.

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
