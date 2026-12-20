# Rule 172: how many largest rotating basins are there?

The [maximum phase/orbit weights](https://github.com/eliottcassidy2000/math/blob/4a220a20aba7ea85205fab6d46c68b9d02a7958c/research/weil-rule172-maximal-phase-versus-orbit-basins.md) determine a further statistic: the number of different translation orbits attaining the largest rotating basin. Let n=7q+r≥52. The answer at r=0 is q−1. For r=1,…,6 use the following parameters:
```
 r   1     2    3     4   5   6
 m   q−1   q    q−1   q   q+1 q
 k   4     1    5     2   1   3
```
The exact count is
```
(1/m) Σ_{d|gcd(m,k)} μ(d) binom(m/d,k/d).
```
In particular the counts at r=2 and 5 are exactly one at every width. Along r=1 the number grows as q³/24 and along r=3 as q⁴/120, even though all winners there have exactly the same phase fiber.

## Why the count is exact

Keep *all ties* in the finite residue certificate from the maximum-weight note. Each reduced winning multiset is unique: at residue zero with a nonuniform gap it is {5,9}; at r=1,…,6 there are 4,1,5,2,1,3 copies of one non-seven gap, respectively (one 5 at r=5, otherwise 9s). The code below verifies uniqueness by enumerating the non-seven multisets and comparing their exact product divided by 3 to the number of sevens they displace. The reduction in the previous note is strict for a large gap except d=13; equality there creates a 6, and replacing any zero-residue submultiset of defects by sevens is strict. Since none of the unique reduced winners contains a 6, no unreduced winning multiset can have a gap 13.

A ring target with a zero is determined, up to translation, by its oriented cyclic list of gaps. (Reflection is not quotiented out.) For r=0 a winning orbit uses one 5 and one 9 and q−2 sevens: fix the 5 and choose one of q−1 slots for the 9. Every such word is primitive because the 5 is unique. The all-seven target has the largest phase fiber but has basin only 7·3^q, strictly below the orbit optimum. For r≠0, the oracle weight result forces the unique best multiset and full spatial period n. A repeated gap word repeats exactly the corresponding spatial pattern, and a primitive word therefore has full spatial period. Its gap word is a binary necklace of length m with k marks. A word that is a d-fold repeat requires d to divide both m and k. Möbius inversion counts primitive indexed words, then division by m counts their necklaces. For comparison there are exactly n/m times binom(m,k) best indexed *phases* for r≠0, including any repeated gap words: start by marking one zero, count n times the number of linear gap lists, and divide by the m possible marked zeros.

```js
const ds=[3,4,5,6,8,9,10,11], best=Array(7).fill(null);
function walk(j,s,p,w){
  if(w.length){
    const r=s%7,t=(s-r)/7,o=best[r];
    const d=o ? p*3n**BigInt(o.t)-o.p*3n**BigInt(t) : 1n;
    if(d>0n)best[r]={p,t,words:[w]};
    if(d===0n)o.words.push(w);
  }
  if(w.length===7)return;
  for(let k=j;k<ds.length;k++){
    const d=ds[k];
    walk(k,s+d,p*BigInt(Math.floor((d-1)/2)),w.concat(d));
  }
}
walk(0,0,1n,[]);
if(JSON.stringify(best.map(x=>x.words))!==
  JSON.stringify([[[5,9]],[[9,9,9,9]],[[9]],[[9,9,9,9,9]],[[9,9]],[[5]],[[9,9,9]]]))
   throw Error("unexpected maximizing gap multiset");
```

The [marked perspective ledger](https://github.com/eliottcassidy2000/math/commit/4a4913a5531c24b8aa9029a97034142a98e39cfb) motivates counting the same object before and after forgetting its root. Here primitiveness is exactly the vanishing stabilizer condition that allows division by the full group size. This counts a solvable Rule 172 control; it is not a statement about Rule 30 or prime gaps.
