# Mixed square-sum label reads retain the mod-4 carry budget under one error

Keep the primitive size-25 square-sum tree reports trusted. Restore measurements about the three remaining variables, with **one arbitrary wrong returned value**. Littlewood's [individual-edge precision test](https://github.com/eliottcassidy2000/numerology/blob/51aa433a003f88ca7be2ec539e1252ca5316270a/atlas/first-25-square-sum-minimal-integral-label-repair.md#carry-precision-on-the-restored-measurements) needs divided Pascal mod 16 even for a known erasure, and raw edge sums cannot correct a wrong value. Allow each query to return one direct edge sum or a signed sum of two named edge sums. Each constituent edge must separately pass the **marked divided** carry test; the error affects the mixed output, not a shared upstream edge sensor.

Then mod 4 on the divided coefficients suffices even under one wrong return. The sharp fixed read budget is **five** over Q and over every prime field F_p with p≥5, but **six** over F₃. These are spectra of the residual **label** problem, not the distinct [Hamilton path bit problem](https://github.com/eliottcassidy2000/math/blob/1a76fafe95fa83185b814e261bed6e8a30a2b82a/research/weil-first25-hamilton-paths-optimal-fault-reading-banks.md). The prime-field result also holds over Z/p^k for the same odd primes: a nonzero label difference has a first nonzero p-adic digit, and the same field code detects it in three or more queries.

## Coordinates and feasible mixes

Give vertex 1 shift t and propagate alternating signs on the coprime tree. Write the isolate shifts u and v for 10 and 20. Relative to any fixed labels consistent with the trusted reports, the four nonzero mod-4-eligible residuals are:

| Restored edge | Divided carry count | Residual |
|---|---:|---|
| 10–15 | 1 | A=u−t |
| 5–20 | 0 | B=v+t |
| 12–24 | 0 | C=−2t |
| 16–20 | 1 | D=v−t=B+C |

The other eligible edge, 3–6, adds zero. At divided mod 2, only B and C remain and every permitted mix misses u. At mod 4 we can work in A,B,C as independent coordinates (over Q or odd residue characteristic), with D=B+C. The usual 2-torsion in recovery of the unscaled t is not removed by these queries.

For Q and p≥5, take the five reports
```
A,  A+B,  A−D,  C,  B−C.
```
Every three of their five rows have determinant of absolute value 1, 2, or 3. Hence any nonzero input is detected in at least three returns. A unique decoding rule is to solve each triple and keep the candidate consistent with at least four reports. Two separate candidates cannot both agree with four reports since they would agree with each other on three. Conversely n≤4 linear reports cannot have distance three on a rank-three space: after deleting any two outputs there are at most two equations. The five-query code actually uses only eight constituent incidences across its five returns.

At p=3 any five-query rank-three linear code of distance at least three is impossible: a 2-by-5 parity check for its image would require five nonzero, pairwise nonparallel columns in F₃². There are only four projective directions. Six feasible reports are
```
A,  A+B,  A−B,  A+D,  A−D,  A+C.
```
Their forms are distinct evaluation points of an affine function of (B,C) on F₃². If this function is not constant, it vanishes on one line with only three points. If constant and nonzero it has no zeros. Hence at least three reports distinguish any two labels, and trying subsets of equations gives the unique decoded input. All six queries again use at most two constituents each at the same divided mod-4 threshold. This is an integral gluing effect of the actual marked rows, not a claim about an arbitrary error-corrupted multiset of square-sum edges.

Three imported mechanisms are the [label-versus-Smith distinction](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/marked-integral-lattice/README.md), [charging the actual row span instead of touched cells](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/adaptive-pivot-charging/README.md), and the [projective first-25 observation test](https://github.com/eliottcassidy2000/numerology/blob/4d247a7816695d50ac6d1bd00fb0ffc157c527c8/atlas/first-25-projective-reduction-and-erasure-test.md). The four-point projective line at 3 really is the obstruction here, while the coprime tree sets the three residual pivots. This does not protect the trusted reports or a physical edge sensor that feeds multiple mixed returns.

## Exact replay

```js
const five=[[1,0,0],[1,1,0],[1,-1,-1],[0,0,1],[0,1,-1]];
const det=(a,b,c)=>a[0]*(b[1]*c[2]-b[2]*c[1])-a[1]*(b[0]*c[2]-b[2]*c[0])+a[2]*(b[0]*c[1]-b[1]*c[0]);
const d=[];
for(let i=0;i<5;i++)for(let j=0;j<i;j++)for(let k=0;k<j;k++)d.push(Math.abs(det(five[i],five[j],five[k])));
if(d.sort().join()!=="1,1,1,1,1,1,1,2,2,3")throw Error("minors");
const six=[[1,0,0],[1,1,0],[1,-1,0],[1,1,1],[1,-1,-1],[1,0,1]];
for(let a=0;a<3;a++)for(let b=0;b<3;b++)for(let c=0;c<3;c++)
 if((a||b||c)&&six.filter(([u,v,w])=>(u*a+v*b+w*c)%3).length<3)throw Error("distance");
```
