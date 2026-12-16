# Sharp local seams between the two six-gap packets

**PROVED (finite local classification); conditional prime realization.** The [shared-cover result](https://github.com/eliottcassidy2000/math/blob/e66467b7c0b680ac561b6d2cdc249474a9c7d593/research/gilbreath-six-gap-shared-crt-sharp-caps.md) clears a single seven-prime packet at shift 3 or 6, and [certified examples](https://github.com/eliottcassidy2000/abstract-structures/blob/e3a06b09dd323dcb7460962d4ab16f8a8de92524/abstract-concepts/gilbreath-six-gap-consecutive-prime-witnesses-and-sharp-full-cover.md) realize each separately. Joining them has a directed effect: **6 followed by 3 can meet across a twin-prime gap; 3 followed by 6 requires a gap of at least 20.** Here a seam gap is the distance from the final marked prime of the first packet to the first marked prime of the second; it may contain unmarked primes.

Use half-offsets E3=(0,3,8,18,29,32,53), E6=(0,6,14,27,41,47,71). Write the proposed starts as s and s+2t, with s odd and t>0. For s>19:

| Ordered shifts | First admissible t | Minimum seam gap | Half-offsets of optional intervening primes at the minimum |
|---|---:|---:|---|
| 3 → 3 | 60 | 14 | 54,57,59 |
| 3 → 6 | 63 | 20 | 54,57,59,60,62 |
| 6 → 3 | 72 | 2 | none |
| 6 → 6 | 75 | 8 | 74 |

At these minima, all unlisted odd positions strictly in the seam are forced composite; **every subset** of the listed positions admits a simultaneous certificate (with no cap imposed on the supplying primes) that makes all other positions composite. This is not just checking each additional prime separately. In particular the twin-prime seam is an admissible 14-prime constellation, not an unconditional twin-prime existence claim.

## Classification

On overlap, each packet's points lying in the other packet's span must be marked in that packet. Checking the only possible starts t from the first packet (because the second start is itself prime) gives only touching at t=max(Ea), for all four ordered types. Every touching choice is ruled out mod 3 (53 and 71 are both 2 mod 3). For distinct packets above 19, any full residue class system modulo p≤19 is impossible: the candidate divisible by p exceeds p. For the two base packets, no prime >13 can be saturated, because there are at most fourteen points. The omitted residues at 3 and 5 give one class mod 15 in each case: 0 for equal shifts, 3 for 3→6, and 12 for 6→3. At 7 the mixed classes have no further restrictions; for 3→3 the allowed residues are {0,1,3,4,6}, and for 6→6 they are {0,1,2,5,6}. Every t passes the endpoint-only tests at 11 and 13. This exactly describes every disjoint endpoint-admissible placement, not merely the nearest one. At the nearest placements, finite checks up to 19 show that all listed optional points can be admitted at once and each unlisted point individually saturates a prime.

## From local admissibility to forced compositeness

The generic lift from the [bounded integer lift card](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/bounded-integer-lift-of-residue-paths.md) has a simple finite version here. Keep the tuple T of points required to be prime. For every odd p up through |T|, choose a missing residue and impose the corresponding nonvanishing CRT start condition at p. For every unmarked half-offset in the full two-packet span, take its own fresh prime larger than both the span and |T|; prescribe that it divides that position. This never hits a marked point. Impose odd s, so all positions of opposite parity are even. The marked linear forms restricted to this one progression are admissible: fixed primes divide none of them, and any other prime exceeds |T|. For large s, assigned divisors are proper. Thus Dickson's conjecture would give infinitely many exactly prescribed prime patterns at each minimum, including every optional subset. Independent admissibility of the two packets alone would not imply this: the touching placements give explicit hostile examples.

```js
const E={3:[0,3,8,18,29,32,53],6:[0,6,14,27,41,47,71]};
const P=[3,5,7,11,13,17,19];
const ok=(S,p)=>new Set(S.map(x=>x%p)).size<p;
const admiss=S=>P.every(p=>ok(S,p));
for(const [a,b,t0,extra] of [
 [3,3,60,[54,57,59]],[3,6,63,[54,57,59,60,62]],
 [6,3,72,[]],[6,6,75,[74]]
]){
 const A=E[a], B=E[b], end=A.at(-1);
 const at=t=>B.map(x=>t+x);
 const match=t=>at(t).every(x=>x>end||A.includes(x)) &&
   A.every(x=>x<t||x>t+B.at(-1)||at(t).includes(x));
 const prime=t=>admiss([...A,...at(t)]);
 if (!match(t0)||!prime(t0)) throw Error('missing winner');
 for(let t=1;t<t0;t++)if(match(t)&&prime(t))throw Error('smaller seam');
 const R={3:a===b?[0]:[0],5:a===b?[0]:a===3?[3]:[2],
   7:a!==b?[0,1,2,3,4,5,6]:a===3?[0,1,3,4,6]:[0,1,2,5,6]};
 for(const p of [3,5,7,11,13]){
  const actual=Array.from({length:p},(_,t)=>t).filter(t=>ok([...A,...at(t)],p));
  if(R[p]?String(R[p])!==String(actual):actual.length!==p)throw Error('residue list');
 }
 const T=[...A,...at(t0)];
 if(!admiss([...T,...extra]))throw Error('optional points do not coexist');
 for(let x=end+1;x<t0;x++)if(admiss([...T,x])!==extra.includes(x))throw Error('wrong optional point');
}
```

The two-packet bridge preserves ordered spacing and selective composite certificates. Like the single-packet theorem, it says nothing about a full prime-difference wall or Gilbreath's conjecture.
