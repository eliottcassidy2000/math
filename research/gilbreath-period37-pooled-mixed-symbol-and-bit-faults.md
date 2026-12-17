# The 37-clock's exact pooled mixed-fault law

The [sign-sum orbit result](https://github.com/eliottcassidy2000/math/blob/470bc1776e6f650f8673a5f0262cbbac7157226d/research/gilbreath-period37-frobenius-pooled-one-symbol-optimum.md) counts arbitrary wrong sums using Hamming distance. The [named-bit vs integer-sum atlas card](https://github.com/eliottcassidy2000/abstract-structures/blob/eec072fb94a67225c7ed766966bcc88afc9ff326/abstract-concepts/frobenius-frame-banks-named-bits-versus-integer-sums.md) observes that one wrong *underlying* bit is only a unit change in a sum; six frames suffice for that model. The remaining question is how those two faults interact when both are present.

**Sharp thresholds, Frobenius-stable frames, colors trusted.**

| Additional faults tolerated | Fewest frames | One witness (orbit leaders) |
|---|---:|---|
| One wrong underlying bit | 6 | 21183 |
| Two or three wrong underlying bits | 12 | 21235, 21746 |
| Four, five, or six wrong underlying bits | 18 | 5308 |
| One arbitrary wrong sum AND one underlying wrong bit | 18 | 1908 |
| One flagged erased sum AND three underlying wrong bits | 18 | 30505 |

One must not choose an orbit by just one metric. Leader 5308 has integer distance 14 but *Hamming distance one*. Leader 18, which corrects one arbitrary wrong sum, has integer distance only 4. The mixed witness 1908 has integer distance 10 and survives removing the two largest differences with distance 3 still remaining.

## Trimmed distance is exact

Write the four absolute count differences between two competing locations in decreasing order. For e flagged erased sums, a arbitrary unflagged wrong sums, and b underlying bit errors, remove the largest min(4,e+2a) differences. Decode exactly if the smallest remaining sum over competing pairs is strictly greater than 2b.

Necessity: an adversary can erase e differing coordinates, apportion up to 2a more differing coordinates between the two explanations as arbitrary corruptions, and split the remaining unit changes along a shortest grid path. If their total is at most 2b, there is an intermediate integer report reachable with b unit changes from either explanation. Such a path stays within the legitimate bounds for pooled counts, and unit changes are realizable by flipping raw signs because each count is the number of ones. Sufficiency: any putative common report uses at most those many removed coordinates across both explanations and a total L1 cost at most 2b on the rest.

## Replay and optimality

In the [single-symbol replay](https://github.com/eliottcassidy2000/math/blob/470bc1776e6f650f8673a5f0262cbbac7157226d/research/gilbreath-period37-frobenius-pooled-one-symbol-optimum.md#exact-replay), for a signed bias vector w, replace the Hamming histogram by the criterion below. For any ambiguous pair the differences are integral because biases share parity. The code checks the exact short-union maxima and all individual length-18 orbits. The only Frobenius-stable bank of size at most 18 that can contain a long orbit is that orbit itself; other such banks are unions of the short orbits.
```js
function trimmed(w){
 const lo=[99,99,99,99];
 for(const row of tests){
   const d=row.map(([i,e,j,f])=>Math.abs(e*w[i]-f*w[j])/2).sort((x,y)=>x-y);
   let s=0;
   for(let i=0;i<4;i++){s+=d[i];lo[3-i]=Math.min(lo[3-i],s);}
 }
 return lo;
}
```
In that replay's loop over orbit leaders a, accumulate the componentwise maximum of trimmed(w) for size 18; this gives **(14,7,3,0)**, with leaders 5308, 30505, 1908 attaining the first, second and third coordinates respectively. For the unions from small, the componentwise maxima by total size n are:
```
 2: 2,0,0,0
 6: 4,2,0,0
 8: 4,0,0,0
12: 8,4,0,0
14: 6,2,0,0
18: 6,2,0,0
```
Each tuple reports the upper envelope at that size, not necessarily a single bank attaining the whole tuple. The short unions can be enumerated by exactly the same subset loop as the Hamming replay, including n=18 for the last row. This result prices a finite auxiliary-clock read and does not bound actual prime gaps.
