# The first possible primes beyond both ends of a capped extremizer

The [self-guard criterion](https://github.com/eliottcassidy2000/math/blob/23b63a0714e88cbbf2d10b9d5c79218deca92ed3/research/gilbreath-extremal-runs-self-guarded-at-both-ends.md) clears all offsets within one cap of either endpoint. Here we compute the first offsets that can actually be added, and test whether the nearest choices at the two ends are compatible.

For a fully admissible normalized template V of size n and diameter D, a new right neighbor at D+d is ruled out exactly when its offset occupies the unique missing class of V at some prime p≤n+1. The analogous left site is −d. This is an unconditional composite guard when all the marked sites and the candidate neighbor are larger than p. After the two individual tests pass, only primes at which V misses exactly two classes can forbid the joint pair, by putting one neighbor in each missing class. Larger primes than n+2 can never be covered. These are rules for the first *admissible* neighbor, not predictions that either added form is prime. If the joint pair passes, Dickson with fresh CRT guards for all other unmarked interior offsets would make both of them the actual neighboring primes simultaneously.

## Census for the unrestricted extremizers

| Gap cap | Diameter | Nearest admissible left/right gap | Templates |
|---:|---:|:---|---:|
| 8 | 188 | (10,22) or reverse | 2 each |
| 8 | 188 | (12,22) or reverse | 1 each |
| 10 | 450 | (16,24) or reverse | 3 each |
| 12 | 1066 | (26,26) | 32 |
| 14 | 1790 | (36,36) | 4 |
| 14 | 1790 | (30,36) or reverse | 5 each |
| 14 | 1800 | (36,26) or reverse | 8 each |
| 14 | 1800 | (30,26) or reverse | 18 each |

In every row the pair is jointly admissible. In particular any real 253-prime cap-14 block of diameter 1790 has both neighboring gaps at least 30; even on the 1800 branch the smaller neighbor is at least 26. The minimal total outside gap for diameter 1790 is 66, and for diameter 1800 it is 56. Thus the span from the preceding prime to the following prime is always at least 1856; both diameter branches attain that same lower bound at the wheel level. The qualified lower bounds apply at sufficiently large starts; the finite-height exclusion through 10^56 already rules out small starts.

For reconstruction, enumerate the normalized extremal templates from the [cap 8](https://github.com/eliottcassidy2000/math/blob/895ba0cf7955d91e13cfff5edd2a602f886d9796/research/gilbreath-gap-eight-six-extremizers-and-sharp-wheel-spacing.md), [cap 10](https://github.com/eliottcassidy2000/math/blob/8af715fc84b770d9d6c381744ec6458fc7ee5b87/research/gilbreath-gap-ten-seventy-five-and-three-deletions.md), [cap 12](https://github.com/eliottcassidy2000/math/blob/f121ba8b721a9ddc300c787cbdf8f383ce9d69ff/research/heraclitus_gap_twelve_165_ceiling_and_64_start_classes.md), and [cap 14](https://github.com/eliottcassidy2000/math/blob/07e060470dcbb351308db82dcadd9b66d56e64ba/research/prime-run-gap-fourteen-admissible-ceiling-253.md) certificates. An independent common base-17 wheel recursion discarding branches below 41, 75, 165 or 253 reproduced the four lists. In each list, the following is the endpoint replay:
```js
function nearest(v) {
 const D=v.at(-1),pr=[];
 for(let q=2;q<=v.length+2;q++)if(pr.every(p=>q%p))pr.push(q);
 const allow=(...add)=>pr.every(p=>new Set([...v,...add].map(x=>(x%p+p)%p)).size<p);
 let l=2,r=2;
 while(!allow(-l))l+=2;
 while(!allow(D+r))r+=2;
 return [D,l,r,allow(-l,D+r)];
}
```

## A one-ended obstruction for common residue one

For the [four marked residue-one cap-ten extremizers](https://github.com/eliottcassidy2000/math/blob/a930247aedb7fd9e0fb05f4c239d52335bfded1d/research/gilbreath-cap-ten-residue-one-four-extremizers-and-start-height.md) the two nearest plain exterior gaps are (8,6) for one diameter-216 word and (6,12) for one diameter-198 word, with the other two words reversed. The two individually nearest sites are jointly admissible in each case, even though the interior still needs separate guards for a conditional consecutive realization.

If the new gap is required to keep residue one, the end whose final half-gap is 3 **cannot extend at any gap size**. At this end mod 3 forces the next half-gap d not to be 1 mod 3. For d≥3 the residue-one condition instead requires d−3≡1 mod 3, impossible. The only remaining candidate d=2 is forbidden at all four templates by prime 13 (the original offsets plus the new exterior offset fill the wheel). At the opposite end, whose half-gap is 2, the first residue-preserving gap is 12 for diameter 198 and 18 for diameter 216. The wheel replay above can include the extra test |d−g|≡1 mod 3, with d the candidate half-gap and g the old endpoint half-gap. This gives a directional obstruction independent of the numerical cap on the next gap; it does not bound the lengths of arbitrary residue-one runs.
