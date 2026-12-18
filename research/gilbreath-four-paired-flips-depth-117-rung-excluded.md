# The apparent next +15 Gilbreath rung fails for four paired flips

The admissible witnesses at 72, 87, and 102 in the [six-flip note](https://github.com/eliottcassidy2000/math/blob/57b0bb320e710fafd2a227cbd50bd2a6e30d6e94/research/gilbreath-six-flips-three-paired-seams-depth-102.md) all use adjacent pairs of row-one flips. The [global five-flip exclusion](https://github.com/eliottcassidy2000/math/blob/fe106fa2430479c24059f003354cf1de4789893d/research/gilbreath-five-flips-single-phase-extra-prime-cutoff-87.md) makes the third rung's budget genuine. But the apparent next +15 step does not hold in the same pairing grammar: **depth 117 has no admissible word with up to four adjacent flip pairs**. Neither does any depth from 114 through 125 in that grammar.

This is an exact finite test of the pairing mechanism, not a bound on arbitrary eight single flips. Impose the following rule inside the known positive-wheel recurrence: a flip can open a pair only at exponent e≥3; if a pair is open, flip again on the very next inverse column. The last physical eligible exponent is 2. This generates exactly the patterns that factor as disjoint adjacent pairs, including patterns of zero, one, two, or three pairs.

At depth 117 the sieve through 13 leaves 2,510 paths, comprising 2,507 distinct named sign/flip words. Of those, 2,484 cover every residue mod 17; the other 23 cover every residue mod 19. Thus the same two extra primes that were useful in closing the global five-flip bound suffice at the apparent next paired rung. At depths 116 and 118 prime 23 also kills named words not killed by 17 or 19 (three and one respectively). That is a check on the actual genealogy of the paired witnesses, not an assumption of periodicity.

## Replay patch

In exact(d,Budget) from the [positive two-flip note](https://github.com/eliottcassidy2000/math/blob/c45f3453c5613bdaa756a417815394c4bf09c527/research/gilbreath-two-lower-inverse-flips-admissible-depth-72.md), replace the two successor pushes after w1 is formed by:

```js
if(b%2===1){
  if(p>1)S.push([j,h1,D+z,b+1,w1,[...F,p],i]);
}else{
  S.push([j,h1,D,b,w1,F,i]);
  if(p>2&&b<Budget)S.push([j,h1,D+z,b+1,w1,[...F,p],i]);
}
```

Then use that exact, and the unchanged vals and ob:

```js
const sizes=[2490,2159,2310,2510,2034,1489,1169,2103,2833,1962,1134,1493];
for(let d=114;d<=125;d++){
 const A=exact(d,8), seen=new Set(), counts={};
 if(A.length!==sizes[d-114])throw Error(d);
 for(const z of A){
  const id=z[4]+"|"+z[5];if(seen.has(id))continue;seen.add(id);
  const killer=ob(vals(d,z[4],z[5]))[0];
  if(!killer)throw Error("admissible paired word at "+d);
  counts[killer]=(counts[killer]??0)+1;
 }
 if(d===117&&(seen.size!==2507||counts[17]!==2484||counts[19]!==23))throw Error("117");
}
```

The result resolves the next advertised finite rung in the paired grammar. It leaves open deeper rungs outside this interval and continuations that break the adjacency pairing. An admissible template would still not be a verified prime tape.
