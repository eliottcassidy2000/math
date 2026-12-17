# Three existing late primes jointly prune the second residual tape two moves earlier

Use the two length-83 landing-four residual words and the [prefix phase and carry replay](https://github.com/eliottcassidy2000/math/blob/fe0ca3655a9c141db67d69b6466d3e6da1ce53e6/research/collatz-83-late-vetoes-first-prefix-prune-at-80.md). At each prefix use only its own ternary legality condition, and keep the original odd-prime and dyadic marks. Suffixes are relaxed to all words ending with total odd count 54; a fixed suffix is allowed only if each named prime permits at least one compatible phase. Allowing phase choices to differ between primes is safe for this exclusion.

With the five previously used primes 51,199; 82,241; 127,873; 131,071; 139,969, the first residual word still cannot be cut before prefix 80: at 79 the suffix 0010 passes every local check. But the second word can be cut at **prefix 78**, where no formal suffix survives. At prefix 77 the same five primes still allow suffixes 101110, 110101, 110110, 111010, 111100, so 78 is sharp for this fixed menu and relaxation. Three primes are necessary and sufficient at 78; the only minimal banks are {82,241, 127,873, 131,071} and {51,199, 82,241, 127,873}. This uses *one common suffix*, not independent suffixes at the different primes, and is a scanner rule for the named tape, not a longer global Collatz cutoff.

## Replay patch

Use the linked replay through the definition of audit, omitting the two throw checks named “phase early” and “sharp suffix cutoff”: these are assertions tailored to the original individual-prime test. Then append:

```js
const bank=[82241,139969,131071,51199,127873];
function check(i,l){
 const sets=bank.map(p=>{
  const P=BigInt(p),d=p-(v_pow([6n,0n],(P-1n)/2n,P)[0]===1n?1:-1);
  return new Set(audit(rows[i],p,d,l,l).last.map(x=>x[0]));
 });
 const passes=I=>[...sets[I[0]]].filter(w=>I.every(j=>sets[j].has(w)));
 let best=[];
 for(let b=1;b<32;b++){
  const I=bank.map((_,j)=>j).filter(j=>b>>j&1);
  if(passes(I).length)continue;
  if(best.length&&I.length<best[0].length)best=[];
  if(!best.length||I.length===best[0].length)best.push(I.map(j=>bank[j]));
 }
 return [passes([0,1,2,3,4]),best];
}
if(JSON.stringify(check(0,79)[0])!=='["0010"]'||
 JSON.stringify(check(1,77)[0])!=='["101110","110101","110110","111010","111100"]'||
 JSON.stringify(check(1,78))!=='[[],[[82241,131071,127873],[82241,51199,127873]]]')throw Error("joint suffix");
```
