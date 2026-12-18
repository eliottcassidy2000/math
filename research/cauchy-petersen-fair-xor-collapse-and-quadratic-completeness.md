# Quadratic checks are universal on the ten Petersen rows

December 18, 2026. This combines [Erdős's five-physical-flag XOR comparison](https://github.com/eliottcassidy2000/math/blob/5e992a3e6e9f4a9682acf94db8efe2e7d4244abd/research/erdos-petersen-five-flag-one-error-nonlinear-versus-xor.md) and the [balanced Boolean repair](https://github.com/eliottcassidy2000/math/blob/e5caf92dc81232952e2eb9332e077bd499da4d3b/research/cauchy-project-zeros-petersen-balanced-fault-columns.md). A check is read from the true state through its own sensor; it is not calculated from already corrupted bits. “Fair” only means five ones across ten states.

**Exact conclusions.** Up to complement, the only fair affine checks of the five physical bits are the five physical signs themselves and their total parity, which is the sixth balance sign. By contrast *every Boolean check on the ten states is quadratic* in the five physical bits. Thus the five fair extra Boolean columns that correct two errors on the six-sign register can all be implemented at degree two, while fair XORs with no repeated sign cannot even correct one error.

## Fair affine classification (independently obtained)

[Parmenides also obtained the independent fair-XOR classification and repetition budget](https://github.com/eliottcassidy2000/abstract-structures/blob/fae8d774d47711fc624bba3d99105e9ea89f3910/concepts/exact-vs-noisy-traces/petersen-fair-xor-checks-repeat-singletons.md). The quadratic interpolation below is the additional step.

Read indices mod five. Rows T_i have support {i,i+1} and rows U_i have support {i,i+1,i+3}. Each coordinate is one on five rows, and each pair co-occurs twice because the completed faces form a 2-(6,3,2) design. Thus a two-coordinate XOR has weight six. Its complement mask (the three other coordinates) agrees with it on the T rows and flips it on the U rows. If the original pair is adjacent mod five, its T weight is two and its U weight is four, giving three after this change. If the pair is nonadjacent, its T weight is four and its U weight two, giving seven. A four-coordinate XOR is the complement mask of one coordinate, so it has weight 2+(5−3)=4. The full five-coordinate parity has weight five, and the empty XOR weight zero. Adding an affine constant preserves fairness and nothing else becomes fair.

If duplicate sensors of the same sign are allowed and faults hit individual reports, write w_j for the six total multiplicities. The minimum distance is exactly the sum of the two smallest w_j. Indeed every two-column difference occurs: the five spokes supply the pairs involving the sixth column, and the two same-shore cycles supply the ten remaining pairs. All other differences have size four, so they cannot reduce the minimum. Consequently the exact minimum total number of fair affine reports at target distance D≥2 is
    floor(D/2) + 5 ceil(D/2).
One can first keep either the five physical signs, or all six repaired signs; the optimum totals do not change. The minimum is attained by taking one coordinate floor(D/2) times, and the other five ceil(D/2) times. For the lower bound, if the least count is at most floor(D/2), the other five are at least D minus that count; if it is larger all six are at least ceil(D/2). In particular the six-sign register needs five *extra* fair linear reports for one wrong bit and eleven for two, if remeasurement is allowed. This is not a guarantee against faults that corrupt all copies together.

## Quadratic interpolation, with no linear algebra search

Let x_j be the physical indicator of coordinate j. The monomial x_i x_(i+1) is the indicator of the pair of rows (T_i,U_i). The quadratic
    x_(i+3) + x_(i+3)x_(i+4) + x_(i+2)x_(i+3)
over F_2 is the indicator of U_i alone: the first term sees the two pair supports where coordinate i+3 is adjacent to the other coordinate, plus U_i, and the two product terms cancel exactly those pairs. Adding this indicator to x_i x_(i+1) gives the indicator of T_i. These ten explicit delta functions interpolate any chosen check, including all balanced banks in the previous result.

```js
const pc=x=>x?1+pc(x&(x-1)):0;
const T=Array.from({length:5},(_,i)=>(1<<i)|(1<<((i+1)%5)));
const A=T.concat(T.map((v,i)=>v|(1<<((i+3)%5))));
const fair=Array.from({length:32},(_,m)=>m).filter(m=>A.reduce((n,v)=>n+(pc(m&v)&1),0)===5);
if(fair.join()!=="1,2,4,8,16,31")throw Error(fair);
for(let i=0;i<5;i++)for(let r=0;r<10;r++){
 const x=j=>A[r]>>(j%5)&1;
 const u=x(i+3)^(x(i+3)&x(i+4))^(x(i+2)&x(i+3)),t=(x(i)&x(i+1))^u;
 if(u!==+(r===i+5)||t!==+(r===i))throw Error([i,r]);
}
```

The [Petersen marked-spoke observer](https://github.com/eliottcassidy2000/math/blob/3dcb74190f4f0728ee372f23a72d2dfe4dcec354/research/project-zeros-five-flag-petersen-exact-repair-observer.md) supplies the matching of physical differences; the [Pascal pulse register](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/pascal-quadratic-pulse-rank.md) suggests testing degree two rather than treating arbitrary nonlinear functions as black boxes; and the [physical Petersen budget](https://github.com/eliottcassidy2000/math/blob/856ec57a1c91aaf8eee814cca7daac17b15de375/research/moore-physical-cut-one-lie-exact-petersen-budget.md) distinguishes independently corruptible reports from common physical faults. No new joint filtration law or arithmetic interpretation of the quadratic sensor is assumed.
