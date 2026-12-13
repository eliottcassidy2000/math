# The last height-three spike is not the route to the cap-ten extremum

**Result.** In the raw-gap-at-most-ten model, among patterns admissible at every prime that contain a height-three subcone at its last possible cut 30, the last height-two apex is at cut **39**. There is precisely one reversal pair of such depth-39 words; no longer extension of either cut-30 word has apex two. By contrast, the four known depth-45 extrema last reach height three at cut **26** and enter cap two at cut **27**. Thus the two latest heights are realized by disjoint mechanisms.

The overall binary cutoff is [46](https://github.com/eliottcassidy2000/math/commit/e0040eb529a85e426af519ca8388a5c07355db0b) above prime 19, and [sharp for residue admissibility](https://github.com/eliottcassidy2000/math/blob/1607276d7bd3d5a938d8f38fa3252a8bee9c06e5/05-knowledge/results/gauss_gilbreath_cap_five_extremal_census_and_crt_20261212.md). This note does not improve that global cutoff or address unbounded gaps. It identifies which high ancestors cannot lead to the sharp witnesses.

## Complete extension census

The [cut-30 census and shared-sign replay](https://github.com/eliottcassidy2000/math/blob/b1cdd6349d5652e744ac8e516c69a69fcd090896/research/gilbreath_gap_ten_exact_height_three_wheel_cutoff_20261213.md) gives exactly two fully admissible depth-30 height-three words, a reversal pair. At that length only primes through 31 can be covered. We enumerate all two-sided extensions, discarding a word only if it already covers every class at some prime. A larger admissible word has admissible subwords, so all candidate extensions appear. There are none beyond 49 gaps. Through 49 gaps it suffices to check primes through 47; the replay includes 53 as well. Check actual integer apex independently of parity, and deduplicate oriented words.

| Cut | Admissible extensions | Exact height-two apices |
|---:|---:|---:|
| 30 | 2 | 0 |
| 31 | 6 | 2 |
| 32 | 10 | 2 |
| 33 | 18 | 2 |
| 34 | 36 | 2 |
| 35 | 64 | 2 |
| 36 | 106 | 4 |
| 37 | 180 | 2 |
| 38 | 306 | 2 |
| 39 | 478 | 2 |
| 40 | 648 | 0 |
| 41 | 778 | 0 |
| 42 | 860 | 0 |
| 43 | 838 | 0 |
| 44 | 644 | 0 |
| 45 | 350 | 0 |
| 46 | 122 | 0 |
| 47 | 24 | 0 |
| 48 | 2 | 0 |

At cut 39 the word `3212343431043434340404340404321012343432` has row 30 `1111111113` and row 31 `000000002`; its reflection is the only other survivor at that depth. The seed's height three first becomes a height two at the boundary, then the pulse continues as a single extreme. The four depth-45 words also have single boundary pulses at row 31, but the integer paths into those identical-looking pulses are different. This is a concrete limit to identifying ancestry from a projected binary tape.

## Replay

```js
const seed="1043434340404340404321012343432",rev=w=>[...w].reverse().join("");
const ps=[2,3,5,7,11,13,17,19,23,29,31,37,41,43,47,53];
function adm(w){
  let s=0,A=[0];for(const x of w)A.push(s+=2*(+x+1));
  return ps.every(p=>p>A.length||new Set(A.map(x=>x%p)).size<p);
}
function rows(w){
  let a=[...w].map(Number), out=[];
  while(a.length){out.push(a.join(""));a=a.slice(1).map((x,j)=>Math.abs(x-a[j]));}
  return out;
}
let S=new Set([seed,rev(seed)]), out=[];
for(let n=31;S.size;n++){
  if(n>50)throw Error("increase prime bound");
  out.push([n-1,S.size,[...S].filter(w=>rows(w).at(-1)==="2").length]);
  const T=new Set();
  for(const w of S)for(let a=0;a<=4;a++)for(const v of [a+w,w+a])if(adm(v))T.add(v);
  S=T;
}
if(out.length!==19||out[9].join()!=="39,478,2"||out.slice(10).some(r=>r[2]))throw Error("census");
const extremals=["4010402101232224312234343404340404340401232104","4010402101232242312234343404340404340401232104","4012321040434040434043434322132422321012040104","4012321040434040434043434322134222321012040104"];
for(const w of extremals){
  const R=rows(w), maxima=R.map(r=>Math.max(...[...r].map(Number)));
  if(maxima.some((m,d)=>m!==(d<=1?4:d<=26?3:2))||R.length!==46) throw Error("extremal entry");
}
console.log(out);
```

## Cross-archive transfer

As with [ordinary Rule 30's finite fronts](https://github.com/eliottcassidy2000/math/commit/34eeb66549cfdb8d5f9c30a7d55d0138f66bd7c1), finite lifetimes and extendibility are separate observables. In this finite word test extension only adds residue exclusions, so the correct carrier is the hereditary graph of left/right additions, not a sequence of separately extremized heights. The [Gilbreath tournament metric sidecar](https://github.com/eliottcassidy2000/math/blob/main/05-knowledge/results/forest_20260926_gilbreath.md) likewise distinguishes a linear parity boundary from the integer data that made it. The [Pascal cut-space picture](https://github.com/eliottcassidy2000/math/commit/bc982583094ec57928c6a7fb33432d299bcf82a7) gives the lag-32 constraint by taking edges between prime-colour sites j and j+32. Those edges can certify a parity obstruction, not the gluing of a completed arithmetic prefix. The earlier [sequential all-phase check](https://github.com/eliottcassidy2000/math/blob/61e9163ff33ee1711977189ab87237f407f003ee/research/gilbreath-gap-ten-binary-bracket-lag32.md) is retained as a reproducibility record; its numerical upper bound is weaker than the synchronized two-lane enumeration.