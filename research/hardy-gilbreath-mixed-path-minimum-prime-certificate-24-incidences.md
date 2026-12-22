# Ten orientation constraints and 24 phase incidences suffice for the mixed-path budget

The exact 17-contact optimum from the [six-vertex mixed path proof](https://github.com/eliottcassidy2000/math/blob/8decf62aee48ae57c54e2328a5ca47d0d8469386/research/hardy-gilbreath-mixed-path-one-erasure-17-pairs.md) need not be lifted on all 32 tapes. For the restricted task of realizing a subset of complete orientation rows that still has one-erasure optimum 17, **ten rows and 24 tape/phase incidences are jointly minimal**. This is an exact *local search target*, not 24 new prime windows nor a full prime lift of the 32 tapes.

Use the earlier orientation codes. Tight rows 16,19,28,23,24,31 already force the same ten pairs as the full tight bank. Residual rows 0,11,21,30 are triples with no tight pairs. Their first two triples share just the diagonal 66, and the two others are mutually disjoint and disjoint from the first pair of triples. They force seven further pairs. Any previously optimal 17-bank still works on this subset, so this subset has budget exactly 17. It uses 6*2+4*3=24 incidences.

## Minimality

Eight or fewer rows cost at most sixteen (two arbitrary contacts from each). For nine rows put D=sum(row sizes)-size(union). If D≤1, selecting two contacts per row can save at most one repetition, requiring at least 17. Conversely D≥2 gives a bank with at most sixteen: either the same contact occurs in at least three rows, or two distinct contacts each occur in at least two rows. Select the indicated contacts in every incident row then complete to two per row. Both cases achieve at least two repeated selections. Consequently nine rows would work iff D≤1. The exact replay below finds no such nine-row subset.

At ten rows, seven or more tight rows let us select all ten tight pairs and at most six more, so a budget-17 subset uses at most six tight rows and at least 24 incidences. Eleven or more rows contain at most eight tight rows in all, giving at least 2*11+3=25 incidences. Here a complete row means all eligible phase pairs are required to have witnesses; we do not rule out certificates defined using partially observed rows, whose deletion capacity can fail instead of raise the intended cost.

```js
function src(o){let a=new Set([1,2,3,4,5,6]);
 for(let i=1;i<=5;i++)a.delete((o>>(i-1)&1)?i+1:i);return [...a];}
const R=Array.from({length:32},(_,o)=>src(o).flatMap(x=>src(o^11).map(y=>10*x+y)));
let best=0,nodes=0;
function dfs(j,n,U,D){
 if(D>1)return;
 best=Math.max(best,n);nodes++;
 for(let k=j;k<32;k++){let V=new Set([...U,...R[k]]);dfs(k+1,n+1,V,D+U.size+R[k].length-V.size);}
}
dfs(0,0,new Set(),0);
if(best!==8||nodes!==21282)throw Error("certificate census");
```

## Targets in Hadamard's sharp-span template 5

Physical masks and local phase classes mod 77 (orientation is mask XOR 24). The source for template and ordering is [Hadamard's sharp span 140 theorem](https://github.com/eliottcassidy2000/math/blob/e6b973951160742079dc06b5e77f2c51f87fa2dc/research/hadamard-gilbreath-mixed-path-140-sharp-span.md).

| Orientation | Mask | Required start phases |
|--:|--:|---|
| 0 | 24 | 26, 40, 75 |
| 11 | 19 | 9, 20, 75 |
| 21 | 13 | 32, 43, 65 |
| 30 | 6 | 38, 52, 59 |
| 16 | 8 | 15, 29 |
| 19 | 11 | 29, 51 |
| 28 | 4 | 4, 60 |
| 23 | 15 | 8, 30 |
| 24 | 0 | 27, 48 |
| 31 | 7 | 16, 30 |

[Shannon's zero-insertion witness](https://github.com/eliottcassidy2000/math/blob/c4ee5edf9cb29f992681b73c1870ab7ea40ab650/research/shannon-gilbreath-140-span-mixed-path-zero-insertion-witness.md), at 32,434,958,201, is already one of these targets (mask 15, phase 30). Independent division verified all 141 positions and exactly ten primes in the specified offsets. Its other phase is 8. This gives one known incidence toward the certificate; it does not certify the one-erasure budget on actual primes alone.

## Three archive transfers
- [S197 minimum-cover polynomial](https://github.com/eliottcassidy2000/math/blob/dba52210f48b7f0c4d85c6029a4b635ee8533ef5/session197/path-polynomials/MINIMUM_COVER_POLYNOMIAL.md): uses component structure to price the endpoint demands.
- [Ferrers nested two-chain schedules](https://github.com/eliottcassidy2000/math/blob/dba52210f48b7f0c4d85c6029a4b635ee8533ef5/research/ferrers-nested-optimal-schedules-two-chains-and-cube-boundary.md): retains enough named rows to force the top budget rather than replaying everything.
- [Gilbreath arbitrary-support hierarchy](https://github.com/eliottcassidy2000/math/blob/dba52210f48b7f0c4d85c6029a4b635ee8533ef5/research/gilbreath-pascal-relative-and-dual-support-hierarchies.md): distinguishes counts of physical incidence from counts of abstract constraints.
