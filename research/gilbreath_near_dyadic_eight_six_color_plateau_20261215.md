# The next near-dyadic Gilbreath screens have 8, 8, 6, then 8 colors

Starting from [Weil's five-color threshold](https://github.com/eliottcassidy2000/math/blob/b2c6bc1cbafab8067625f03e6c3e7ab985c5db0f/research/gilbreath_pascal_first_column_defect_sharp_five_colors_20261215.md), put M=2^k−r. For odd k≥7, the exact numbers of first-column parity patterns at the first possible ambiguous column are

| r | k | k+2 | k+4 | k+6 | k+8 |
|---|---:|---:|---:|---:|---:|
| number | 5 | 8 | 8 | 6 | 8 |

The k+2 and k+4 columns also work for k=5. These are exact *nonnegative integer pinned-wall* counts, not counts of actual overflowing prime cells. The loss of two colors at k+6 is a height obstruction invisible to the first-column weights and parity alone.

## Necessary supports

Use the paired cones for the two parents A,B in column k+1. They require D_A≤2r and D_B=2r, where D is the defect from 2^(k+1). Number their k+2 shared-and-exterior first-column leaves from 0 through k+1. The Pascal defect bounds and parity from the cited five-color result force every zero to lie in {0,1,k,k+1}, since r<binom(k,2) in the new cases. Let a,b,c,d be the four zero flags in that order. Then
```
a+kb+c ≤ r,    b+kc+d ≤ r,    b+kc+d ≡ r mod 2.
```
Here every higher non-plus correction to half the defect contributes the right parent's *even* value times its Pascal multiplicity. For r=k+2,k+4,k+6,k+8 the displayed constraints allow the following eight zero sets:
```
{1}, {0,1}, {k}, {0,k}, {k+1}, {0,k+1}, {1,k,k+1}, {0,1,k,k+1}.
```

## Attainment by switches on the outside right edge

Use plus throughout A, and throughout B except its outside right edge, which is not in A. At level h on that edge the fixed parent is 2^(h−1)−2c, except at h=k+1 where it is 2^k−2(c+b). The other parent is the previous edge value. Add or subtract that value.

If c=0, before the last level this edge realizes every half-defect from 0 through 2^(k−1) of the parity d, as in the five-color proof (at stage h the two copies are related by reflection around half the capacity). Choose r−b, then add at the last level. This works for each applicable r in the table.

If c=1, parity gives (b,d)=(0,0) or (1,1). With all plus the half-defect of B is k+b+d. The following lists the levels at which to subtract; all other levels use plus. Direct application of the edge recurrence gives the required exact half-defect.

| (b,d) | r=k+2 | r=k+4 | r=k+6 | r=k+8 |
|---|---|---|---|---|
| (0,0) | 3 | 4 | 4,5 | 3,5 |
| (1,1) | none | 4 | impossible (below) | 4,5 |

These operations never make a negative cell. The final ambiguous inverse cell can use A−B or A+B: A≥B, their difference is 2B=4M, and the cell can be placed at the terminal corner. The two arrays then agree elsewhere and their wall is pinned to 1.

## Why exactly the last two colors disappear at r=k+6

In those two colors, B has zeros at its first, penultimate and last leaves. The all-plus half-defect is k+2, leaving a correction budget of only 4. In any ancestor of A or B only its own leaf cone is relevant; here restrict to B. A right parent in column j≥5 has at most j+1 units of half-defect from those three leaves: the first and last are each exterior if present, and the penultimate has Pascal weight at most j−1. Every additional half-defect at that parent is at most the global budget 4, since all corrections are nonnegative and the propagation multiplicity to B is at least one. Its actual height is at least 2^j−2(j+5)>4. Thus no nonzero minus correction at a level h≥6 can fit the budget.

At levels 2≤h≤5, a strictly interior gate has multiplicity at least k+1−h≥3. A nonzero subtracted parent is even and at least 2, so again no interior gate can contribute. Zero-cost subtractions do not alter the value. The low outside left edge cannot subtract: its initial leaf is zero and its inward neighbor is maximal at each of these levels, so its left parent stays strictly smaller. Only the low outside right edge remains.

That edge starts at 0; through levels 2 and 3 its values are 0,2 with no possible positive correction. At level 4 the driver is 6, giving heights 8 (no charge) or 4 (charge 2). At level 5, subtracting costs 8 in the former case or an additional 4 in the latter. Hence the total charge cannot equal 4. This excludes both choices of the left exterior flag a. It is the actual correction weights, not a new first-column inequality, that disallow them.

## Actual-prime parity screen

Using the first 262,144 half-gaps after prime 3 (last prime 3,681,151), compute column-one bits by the binary Pascal transform. Scan the indicated first-column windows for the eight patterns and for the reduced six (only where k≥7 in the latter case). At k=13 there are 58 and 41 candidate windows, respectively; at k=15 there are 18 and 13; at k=17 there are 2 and 1; at k=19,21,23 neither screen finds any. This scans only actual first-column **parities**. They are computable without the wall; the interpretation as heights 0 and 2, and hence the obstruction, still requires the wall segment already known.

```js
const N=1<<18,B=4500000,C=new Uint8Array(B+1),p=[];
for(let x=2;x<=B&&p.length<N+2;x++)if(!C[x]){
 p.push(x);for(let y=x*x;y<=B;y+=x)C[y]=1;
}
const v=Uint8Array.from({length:N},(_,i)=>((p[i+2]-p[i+1])/2)&1);
for(let s=1;s<N;s*=2)for(let j=0;j<N;j++)if(j&s)v[j]^=v[j-s];
const yes=new Set([2,3,4,5,8,9,14,15]);
for(let k=5;k<=23;k+=2){
 let eight=0,six=0;
 for(let j=0;j+k+1<N;j++){
  const m=1-v[j]+2*(1-v[j+1])+4*(1-v[j+k])+8*(1-v[j+k+1]);
  if(!yes.has(m))continue;
  let ok=true;for(let h=2;h<k;h++)if(!v[j+h]){ok=false;break;}
  if(ok){eight++;if(m<14)six++;}
 }
 console.log(k,eight,six);
}
```
