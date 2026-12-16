# Two genuine prime collar aliases have sharp admissible start separation 192

Use the [billion-prime census](https://github.com/eliottcassidy2000/math/blob/e3e484e3954d5194261604d2853b4167f985d13a/research/gilbreath-six-twelve-prime-collars-billion-and-trace-alias.md). Its marked words A=1212221 and B=1222121, after an initial gap 4 and with digits denoting 6 and 12, have the same span, multiset and wall trace but distinct drivers. Their two starts in that census are far apart. How close could these particular words occur?

For starts greater than 17, **B then A needs separation at least 192; A then B needs at least 228**. Both separations are admissible and are attained infinitely often *conditional on Dickson's prime-tuple conjecture*. There is no new unconditional actual-prime example at either separation. The absolute cap 13 for one word is also conditionally sharp: all five length-13 wheel survivors are prime-admissible, four with the first-gap mark.

## Exact two-word screen

Their required prime offsets are
```
A: 0 4 10 22 28 40 52 64 70
B: 0 4 10 22 34 46 52 64 70
```
A proposed even separation first has to avoid a prime/composite conflict on the overlap of the two intervals. If compatible there, test whether the union of translated prime offsets misses a residue at every prime. There are at most 18 offsets, so only primes <=17 matter. At the two first allowed separations, the available omitted offset residues mod (3,5,7,11,13,17) are:
```
A then B, 228: {2} {1} {2,6} {2,3} {8} {14,15,16}
B then A, 192: {2} {3} {2,5} {6,7} {3} {3,8,14}
```
Thus no earlier separation is possible for actual starts >17, but the finite wheel alone does not prove the first allowed ones occur.

## Consecutiveness, not just simultaneous primality

For any compatible admissible finite union of prime offsets P and required composite offsets H, assign each h in H a distinct auxiliary prime larger than the entire span and impose n ≡ -h modulo it. CRT chooses a progression. None of the forced prime values n+x with x in P loses primitivity at these auxiliary primes: x−h is nonzero and smaller in magnitude. Other primes retain the original admissibility because the progression step is a unit there. Dickson applied to the resulting linear forms gives arbitrarily large n with all marked primes. Every required intermediate composite is then genuinely composite, not the auxiliary prime itself. So this conditional test applies to consecutive-prime words and to the two separated collars, even though no conditions were imposed in the middle between collars.

For one length-13 word there are only 15 prime offsets, so the wheel up to 13 is already the full admissibility criterion. The listed five survivors at length 13 leave no survivor at 14, confirming the [5–7–11 cap](https://github.com/eliottcassidy2000/math/blob/812fee980682dc303ddcf37a5174c497b3775bbe/research/gilbreath-six-twelve-collar-wheel-5-7-11-cutoff.md). Thus the gap between the observed eight-gap record and 13 cannot be closed by testing individual omitted prime residues, or even by also demanding, in the CRT sense, that all interior nonmarks are composite. This is a local collar statement, not a leading-wall bound for Gilbreath.

## Replay
```js
const offsets=w=>[...w].reduce((a,x)=>(a.push(a.at(-1)+6*+x),a),[0,4]);
const wheel=[2,3,5,7,11,13,17];
const misses=A=>wheel.every(q=>new Set(A.map(x=>x%q)).size<q);
for(const [w,v,want] of [["1212221","1222121",228],["1222121","1212221",192]]){
  const A=offsets(w);
  const admiss=d=>{
    const B=offsets(v).map(x=>x+d);
    return !A.some(x=>x>=d&&x<=B.at(-1)&&!B.includes(x))
      && !B.some(x=>x<=A.at(-1)&&!A.includes(x)) && misses([...A,...B]);
  };
  let d=2;while(d<=want&&!admiss(d))d+=2;
  if(d!==want)throw Error([w,v,d,want]);
}
let words=[""];
for(let i=1;i<=14;i++){
  words=words.flatMap(w=>[w+"1",w+"2"]).filter(w=>misses(offsets(w)));
  if(i===13&&words.join()!=="1121221112111,1121222121112,1212212211122,1221112111221,2211122122121")throw Error(words);
  if(i===14&&words.length)throw Error(words);
}
```
