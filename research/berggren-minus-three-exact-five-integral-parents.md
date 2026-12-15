# The fixed −3 twist has exactly four integral parent parameters, just one primitive slope above one

The [rank-one calculation](https://github.com/eliottcassidy2000/math/blob/a377b2d454360da168bc397b128f21812c4750fc/research/berggren-minus-three-orientation-rank-one-and-tree-sparsity.md) gives infinitely many rational parents on the fixed −3 twist. On the **integer slope spine**, there is an elementary exact cutoff: the only integer t with 3Q(t) square are
```
t = 0, 1, 2, 3.
```
Thus the only integer slopes t>1 are 2 and 3, and only **t=2** has opposite parity with the unit denominator. The parabolic branch C:(m,n)→(m+2n,n), started at (2,1), never returns to the fixed twist after its initial point. On that branch the hypotenuses include the familiar Fermat rungs (2^(2^(j−1)))²+1 for j≥1. This is a fixed-twist statement and does not exclude a further Fermat prime.

## One bounded difference of squares

For Q(t)=3t⁴−16t³+30t²−32t+27 complete the exact identity
```
3Q(t) = (3t²−8t+4)² + 2(t−8)² − 63.
```
Set A=3t²−8t+4 and R=2t²−32t+65. For |t|≥16 we have A>0 and R>0 (at 16 it is 65, and at −16 larger). Also R<2A+1 because 2A+1−R=4(t²+4t−14), positive for |t|≥16. Thus in both tails 3Q is strictly between A² and (A+1)². Check the finitely many integers −15≤t≤15. They give 0,1,2,3 only.

```js
const hits=[];
for(let t=-15;t<=15;t++){
 const A=3*t*t-8*t+4,Y=A*A+2*(t-8)**2-63;
 if(Number.isInteger(Math.sqrt(Y)))hits.push(t);
}
if(hits.join()!=="0,1,2,3")throw hits;
```

The identity distinguishes a fixed denominator, where the lower-order gap is smaller than a single square interval in both tails, from the unrestricted common twist, where denominators can grow. It is not a uniform cutoff for other twists or for rational parents.
