# Transporting cut parity sharpens odd Fermat omission rungs

**Mixed-prime quotient.** Keep all small-prime slots and the twelve marked slots at 274177. For rung k, the required distance is 136802−5k. The following upper bounds on omissions **including zero** improve the respective ranked-lag bounds by one:

| Rung | 29 | 31 | 35 | 39 | 43 | 47 |
| :-- | --: | --: | --: | --: | --: | --: |
| Previous three-lag price bound | 459 | 488 | 544 | 599 | 654 | 709 |
| With parity transfer | **458** | **487** | **543** | **598** | **653** | **708** |

These are upper bounds only. The argument strengthens [the ranked prices after the break](https://github.com/eliottcassidy2000/math/blob/6e57c553fbdc78f73777fd6fda17f3a86085a606/research/fermat_phase_mixed_rung26_411_omissions_and_post_break_ranked_bounds_20261214.md), and turns [the saturated lag-parity observation](https://github.com/eliottcassidy2000/math/blob/61e5ea7389c5d18821693399aadfd60125f098ff/research/fermat_phase_mixed_staircase_secondary_lag_break_20261214.md) into an inequality that remains valid **without** saturation.

## The price of an odd ceiling

Let L_h(t) be the number of omitted slots separating t from t+h mod 64, and let P_t be the XOR of all omitted slots' bits at phase t. Then
```
L_h(t) mod 2 = P_t XOR P_(t+h).
```
All lag-8, lag-12 and lag-28 pairs join different quotient classes while sharing a CRT residue. They can therefore have identical small-prime answers. The full large-bank distances at those lags are 136848, 136892 and 136802, so the individual ceilings for omission loads are respectively 46+5k, 90+5k and 5k.

Let the sum of deficits on the 64 critical edges be δ=Σ_t (5k−L_28(t)). At most δ of the lag-28 edge parities differ from k mod 2, because each discrepancy needs at least one integer deficit. Now **two lag-28 steps are a lag-8 step in reverse**. The two expected lag-28 parities cancel, so an odd lag-8 load requires an exceptional parity at one of its two transported lag-28 edges. Each exceptional edge occurs in two such tests. Consequently at most 2δ lag-8 loads can be odd. At odd k the lag-8 ceiling is odd; every even load then loses an additional unit against that ceiling. Thus
```
Σ_t L_8(t) ≤ 64(46+5k) − max(0,64−2δ).
```

Use nonnegative prices a,b,c on lags 8,12,28. The actual weighted load is at most the ordinary weighted ceiling minus
```
cδ + a max(0,64−2δ).
```
When c≥2a this deduction is at least **64a**, independently of δ. Deficits can improve the parity fit at lag 8, but their own price more than pays for that improvement. Unlike a parity restriction imposed only at equality, this applies to every deck at an odd rung.

## Integer ranked checks

For each row use prices (a,b,c) respectively (3,1,11), (3,1,9), (3,1,7), (3,1,7), (3,1,7), and (2,1,6). Compute each eligible nonzero physical slot's charge by its three actual cut weights. The cheapest U distinct nonzero slots, for U the displayed upper bound including zero, already exceed the discounted budget. The positive excess margins are 32, 24, 128, 128, 128, and 8. Therefore one cannot omit U nonzero slots; including zero leaves total at most U.

The general move links the [named critical-cycle cut ledger](https://github.com/eliottcassidy2000/abstract-structures/blob/f13351a0fb649b678cc9aa2dbb2451690fdf3eef/abstract-concepts/fermat-phase-quotient/critical-cycle-omission-packing.md) with the [weighted parity principle](https://github.com/eliottcassidy2000/math/blob/801670cf8ecdd8f37d6fe5204b6711540b97ea24/research/fermat_phase_weighted_physical_gap_cut_lower_bounds_20261214.md): the parity information is an XOR of the *same physical columns*. It is not an extra raw slot, nor an assumed symmetry of the chosen deck.

```js
const p=274177,keep=new Set([230600,211838,113579,173483,50230,213198,267043,42555,155399,94949,133547,135026]);
const sq=new Uint8Array(p);for(let i=0;i<p;i++)sq[i*i%p]=1;
const R=Uint8Array.from(sq,(_,k)=>sq[((k+2)**2-2+p)%p]);
const C=[];for(let i=0,a=2**19%p;i<64;i++,a=4*a%p)C.push(a);


const census=[];
for(let k=1;k<p;k++)if(!keep.has(k)){
 const t=C.map(a=>R[a*k%p]);
 census.push([8,12,28].map(g=>t.reduce((s,v,i)=>s+(v^t[(i+g)&63]),0)));
}
const checks=[[29,458,3,1,11],[31,487,3,1,9],[35,543,3,1,7],[39,598,3,1,7],[43,653,3,1,7],[47,708,2,1,6]];
let answer=[];
for(const [k,U,a,b,c] of checks){
 if(k%2!==1||c<2*a)throw Error("wrong regime");
 const budget=64*((46+5*k)*a+(90+5*k)*b+5*k*c-a);
 const scores=census.map(([x,y,z])=>a*x+b*y+c*z).sort((u,v)=>u-v);
 const needed=scores.slice(0,U).reduce((u,v)=>u+v,0);
 if(needed<=budget)throw Error(JSON.stringify([k,budget,needed]));
 answer.push([k,U,needed-budget]);
}
console.log(answer);

```
