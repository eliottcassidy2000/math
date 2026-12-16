# Two exact overlap layers still force linearly many adaptive seed reads

For a nonnegative row a, let D(a) be its adjacent absolute differences. Supply its exact adjacent minima, its total mass and its two ordered endpoints, and also the same complete record for D(a). After those two records are supplied, allow arbitrary adaptive exact contiguous sums of the original seed row. We want the parity of the apex. This is the **interior half-gap model**, not the prime-2 wall parity (which is always odd).

**Theorem.** At depths r=2^k−3, k≥4, some two-layer records for strictly positive seeds with heights in {1,2,3} still require at least 2^(k−3)−1 adaptive additional seed interval reports. On the explicit family attaining this lower bound, that many reports suffice, without adaptation. For fixed reports with e wrong answers and s erasures, the exact budget on that family is (2e+s+1)(2^(k−3)−1) if repetitions are allowed.

## Hidden choices with two records fixed

The [actual-prime collision](https://github.com/eliottcassidy2000/math/blob/eaff8172762de4428f04acb868b0d0319650a72b/research/gilbreath-oriented-overlap-fibers-and-sharp-seed-pools.md) motivates tiling a simpler integer switch. Over the six sites surrounding a pair, the two words are
```
1,1,2,3,1,1       1,1,3,2,1,1
0,1,1,2,0         0,2,1,1,0      (first fold)
```
Their seed minima are 1,1,2,1,1 and their first-fold minima are 0,1,1,0. Both layers' masses and ordered endpoints agree. Put pairs at p,p+1 for p=3,7,11,…, with p+3≤r, and set all other sites to 1. There are M=2^(k−2)−2 pairs. The switches are independent: adjacent six-site windows share only the two intervening 1s (and their zero first-fold difference). No new minimum crosses that shared zero without already occurring in one of the two displayed packets. All 2^M seeds have one exact two-layer record. Their cap of three is global by nonnegativity and preservation of a maximum bound under absolute difference.

The parity of the depth-r apex uses precisely the seed positions that are submasks of r. Here among interior indices the marked residues are 0 and 1 mod 4; each pair thus has one marked and one unmarked site. Swapping either way toggles the apex parity, so apart from the known base constant the apex bit is the XOR of all M switches.

## Adaptive lower bound and explicit reads

Any one interval exposes at most two switches: including both entries of any pair gives the constant 5, and only intervals cut between the paired entries can expose a choice. On any adaptive transcript with fewer than M/2 reads, at least one unexposed switch can be flipped without changing any previously chosen query or answer. Its apex parity changes. This rules out the smaller budget even for exact, not just parity, answers. For the matching upper bound, pair up switch locations p<q and read the interval [p+1,q]. Subtract its baseline sum on the all-unswapped seed and reduce mod 2; the answer is the XOR of those two switches. Take the XOR of all pair reports.

For the fixed faulty model, if one switch changes fewer than d=2e+s+1 reports then two distinct target parities can give the same corrupted record: erase up to s differing answers and split the rest between at most e modifications of each. Since a report touches at most two switches, q≥dM/2. Repeat each pair report d times and use its majority after erasures for equality. This argument does not assert that the same fault lower bound holds under adaptive noisy queries.

The archive's [hidden A000568 symmetry](https://github.com/eliottcassidy2000/math/blob/a0d56c5607ce0fe302f6ffdbf00736310b995c67/05-knowledge/results/a000568_hidden_symmetry_20261115/README.md) has rigid strong families with exponentially many classes sharing one exact path-cover profile. Here the carrier is a strip rather than a tournament and the equal profile is the two-layer record. The new part is the precise read cost of a particular named invariant on the resulting product family, not an equivalence between the two models. The switched strips need not be realizable by consecutive primes and do not test whether an anchored absolute-difference wall can exceed 1.

## Replay

All 16,452 rows for k=4,5,6 were checked, including the full integer fold and each two-layer record.
```js
let checked=0;
const fold=a=>a.slice(1).map((v,i)=>Math.abs(v-a[i]));
const sig=a=>[a[0],a.at(-1),a.reduce((x,y)=>x+y,0),
  ...a.slice(1).map((v,i)=>Math.min(v,a[i]))].join();
const apex=a=>{while(a.length>1)a=fold(a);return a[0];};
for(let k=4;k<=6;k++){
  const r=2**k-3,P=Array.from({length:2**(k-2)-2},(_,i)=>3+4*i);
  const make=s=>{let a=Array(r+1).fill(1);P.forEach((p,j)=>{
    const b=(s>>j)&1;a[p]=2+b;a[p+1]=3-b;});return a;};
  const base=make(0),mod=apex(base)%2;
  const sums=a=>P.filter((_,j)=>j%2===0).map((p,j)=>
    a.slice(p+1,P[2*j+1]+1).reduce((x,y)=>x+y,0));
  const ref=sums(base);
  for(let s=0;s<(1<<P.length);s++){
    const a=make(s);
    if(sig(base)!==sig(a)||sig(fold(base))!==sig(fold(a)))throw Error('record');
    const b=sums(a).reduce((q,w,j)=>q^((w-ref[j])&1),0);
    if((apex(a)&1)!==(b^mod))throw Error('parity');
    checked++;
  }
}
if(checked!==16452)throw Error(checked);
```
