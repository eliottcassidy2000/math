# Coarse arithmetic certificates for three actual late-reset obstructions

[Hardy's true-prefix scan](https://github.com/eliottcassidy2000/math/blob/9cbb62c79db07730016cb2355a399ce0e7064adb/research/hardy-gilbreath-binary-reset-first-prefix-obstructions.md) identifies three late nonbinary cells as the reset deadline moves. Their actual height is 2. Each is also forced by **local coarse bands, parities, and the two endpoint primes**: use the wheel through 47, plus 193 and 613. This is a certificate of a surviving obstruction, not a proof that everything else has already cooled. The named endpoint primes are supplied here, unlike in the long rooted seed acquisition.

| Depth | Prime endpoints of raw cone | 47-wheel completions by apex |
|---:|---|---|
|128|4,640,599 to 4,642,787|144 at height 2|
|133|7,621,249 to 7,623,457|64 at 0 and 64 at 2|
|145|11,113,741 to 11,116,219|64 at 0 and 160 at 2|

The false tapes in the depth-133 cone have common rejecting primes **613, 12433**. Those at depth 145 have common rejecting primes **193, 233, 47701, 57587**. These sets are disjoint, so no single extra prime works for both. All **eight** optimal two-extra-prime panels use one from each set; {193,613} uniquely minimizes the largest extra prime among them. The count of eight is from a full exact hitting-set enumeration, not just the common-prime argument (which alone only rules out one).

On the actual tapes the larger-parent ancestry traces these three height-two cells back to the raw half-gaps **59,70,77**, paying sibling toll totals **57,68,75** respectively. For the depth-145 cell the raw gap is 11,113,933 to 11,114,087; it is eleven entries inside the cone, so its live ancestry is not simply a boundary diagonal.

## Replay

For each table interval enumerate its consecutive primes by trial division. Build the two-value bands (1 and 2 singleton, otherwise the four-wide bin beginning at 3,7,… plus parity) and forget the exact gaps. Starting at the left endpoint, keep all paths of successive candidate prime positions, testing each proper divisibility by primes through 47. Prune paths without a suffix to the named right endpoint. Directly fold every surviving half-gap word. For each height-zero word, trial-divide each composite candidate position and take the union of its prime factors. The exact two-prime hitting-set check is:

```js
// F contains the 128 complete rejection lists for false words.
let hit=new Set(), primes=[...new Set(F.flat())];
if(primes.some(p=>F.every(a=>a.includes(p))))throw Error("one test");
for(const p of primes)for(const q of primes)if(p<q&&F.every(a=>a.includes(p)||a.includes(q)))hit.add(p+","+q);
const expect=[613,12433].flatMap(p=>[193,233,47701,57587].map(q=>[p,q].sort((a,b)=>a-b).join(",")));
if(hit.size!==8||expect.some(x=>!hit.has(x)))throw Error("two-test panel");
```

The raw-site inputs of a cell at depth d are exactly d+1 consecutive half-gaps, so the certifications apply to the named cells independently of how the rest of the prime tape is modeled. They give no bound on the location or height of the next surviving cone.
