# Exact singular-series weight per span for 514 sharp wheel lifts

Apply [Heraclitus's singular-series comparison](https://github.com/eliottcassidy2000/math/blob/4b02e04d600c7be37f1db5193e0d73b0fba45b4f/research/heraclitus-gilbreath-palette-extremal-words-singular-series-ranking.md) to the [sharp lifts of the {2,26,50} palette](https://github.com/eliottcassidy2000/math/blob/32db7c075741dabedeb5dd31e671004ff39492c5/research/euclid-gilbreath-two-wheel-sharpness-full-wheel-lift.md). There are 514 last-hot words passing the two original wheels, and precisely 14 at minimum full-wheel scale 3. The others need minimum scales 21 (302 words), 33 (two), or 231 (196). All positions are zero-based.

**Main comparison:** Among all 514 words and all their admissible integer multiples, the greatest Hardy–Littlewood weight *per unit span* belongs to the scale-3 reversal pair with short positions **(5,7,10)** and **(5,8,10)**. The same pair also attains [Lagrange's minimum of 283 extra CRT guards](https://github.com/eliottcassidy2000/math/blob/1528d7ce88afcb794b5d87065ab51b16db038dae/research/lagrange-gilbreath-sharp-witness-guard-wheel-budget.md) at the 29-wheel threshold within the scale-3 bank. The criteria are different; their optimum sets happen to intersect.

## Why the infinite multiplier search is exact

For offsets S and p-occupancy ν, scaling by an integer unit at p changes nothing. An extra prime p in the scale replaces ν by 1, so once the word is admissible its singular series gains the factor (p−1)/(p−ν). Its span has grown by p (or more), and (p−1)/(p−ν)≤p−1<p. Extra powers of primes already used affect only span. Thus the ratio weight/span strictly decreases along every proper multiple of the minimum admissible scale. Raw weight by itself has no maximum over unbounded scales; the price on span matters.

Every original word spans 656 with even offsets. All occupied residue counts above p=328 are therefore identical (17), even after one of the *minimum* scales, which only use primes below 18. Compare integers W=∏_(p≤328)(p−ν(p)) at the repaired occupancy counts; denominators are common. The scores are W/K up to one common positive constant. In the 14-word bank there are seven distinct weights, tied only by reversal. The largest-to-smallest factor is exactly 78815474595000000/4749942527101247. Among *minimum-scale representatives* without span normalization the top raw weight instead comes from positions (3,7,11), (3,8,11), (4,7,12), (4,8,12), all at scale 231. It is about 20.709 times the best scale-3 weight, but spans 77 times as far.

## Replay
```js
const ps=[];
for(let p=2;p<=328;p++)if(ps.every(q=>p%q))ps.push(p);
const bank=[];
for(let a=0;a<16;a++)for(let b=a+1;b<16;b++)for(let c=b+1;c<16;c++){
 const marks=[a,b,c],S=[0];
 for(let i=0;i<16;i++)S.push(S.at(-1)+(marks.includes(i)?2:50));
 const V=ps.map(p=>new Set(S.map(x=>x%p)).size);
 if(V[ps.indexOf(5)]===5||V[ps.indexOf(13)]===13)continue;
 let K=1,W=1n;
 for(let i=0;i<ps.length;i++){
  const p=ps[i],bad=V[i]===p;
  if(bad)K*=p;
  W*=BigInt(p-(bad?1:V[i]));
 }
 bank.push({marks,K,W});
}
const cmp=(a,b)=>a>b?-1:a<b?1:0;
bank.sort((a,b)=>cmp(a.W*BigInt(b.K),b.W*BigInt(a.K)));
const top=bank.filter(x=>x.W*BigInt(bank[0].K)===bank[0].W*BigInt(x.K));
if(bank.length!==514||String(top.map(x=>x.marks))!=='5,7,10,5,8,10')throw Error('frontier');
```

These are unconditional arithmetic comparisons of the fixed-pattern weights. Counts of actual consecutive-prime occurrences still require the corresponding prime-tuples asymptotics (including one-extra-site terms if removing intervening primes). The charged span is a chosen arithmetic efficiency measure, not a probabilistic guarantee. None of this is a leading-wall bound.
