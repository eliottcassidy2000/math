# Exact mixed prime/read frontier at two million gaps

With 2,097,152 standard half-gap bands and parities and start 3, keep the inherited ten-prime panel {3,5,13,43,47,67,193,761,1223,1409}. The final-prefix target is that row 161 is binary; parity then determines it exactly. Extra prime tests must be ≤1409. An exact read supplies the observed half-gap at one named zero-based position, not a checkpoint prime. The ten inherited tests and the coarse measurements are trusted. The following are the sharp minimum counts of fixed exact reads as a function of the allowed number of extra prime tests:

| Extra tests | Ordinary | With any one added test **or** exact read erased |
|---:|---:|---:|
| 0 | 4 | 9 |
| 1 | 2 | 6 |
| 2 | 1 | 5 |
| 3 | 0 | 4 |
| 4 or more | 0 | 3 |

For instance, one extra test at 11 and reads at 1094423 and 1319944 certify the row. A one-erasure bank using seven additions is tests {11,17,61,151} with reads {1094423,1319944,1319942}. Seven total additions is optimal for one-erasure tolerance under the ceiling, though test and raw-read units are not computationally equivalent. The guarantee does not protect against a wrong report, a lost inherited test, or an arbitrary compatible tape as the source of the exact reads.

## Only six mixed clauses survive

Take the complete 555 bad cylinders in the [arithmetic census](https://github.com/eliottcassidy2000/math/blob/41ee84c61b1c735b1a6f524f37be207eae037630/research/shannon-gilbreath-two-million-sharp161-three-prime-augmentation.md). For each, record on the **same** leaf the union of prime factors of proposed composite positions (cut off above 1409) and the exact raw positions in prescribed blocks where it differs from the true tape. An omitted block can always be filled with the observed option, which satisfies any actual exact read and any valid prime test. Thus a cylinder survives exactly when no selected measurement belongs to its clause. Taking inclusion-minimal clauses in the *combined* label space, not using the two separate projections, yields:

| Eligible prime tests | Eligible raw positions |
|---|---|
| 151 | 1094423,1094424 |
| 61 | 1319944,1319945 |
| 11 | 1319942,1319943 |
| 11,23,61 | 1319942,1319945 |
| 11,17,53,521 | 1319932,1319935 |
| 11,23,31,53,61,409 | 1319942,1319946 |

Cover every clause at least once for ordinary certification, at least twice for one erased selected measurement. Inclusion pruning remains valid for twofold cover. In particular the first three disjoint clauses each contain just one prime, which forces at least three physical reads in *every* one-erasure bank with this ceiling. Their disjointness also bounds ordinary certification from below by three additions overall. The projection to raw sites recovers [the six-pair graph](https://github.com/eliottcassidy2000/math/blob/5e18c1ea79ebda2cacf39e6e9e211b0694a3028d/research/shannon-gilbreath-two-million-exact-six-pair-omission-graph.md).

## Replay

Use the pinned arithmetic census's streamWheel, or the pinned six-pair note's faster local-cone replay on its 17 certified hot cells. At each branch (block v, option h), accumulate **both** factors(v,h) from streamWheel and the indices j in that block for which blocks[v].opts[h][j−blocks[v].a] differs from raw[j]. At each of the 555 bad leaves output the union of both named lists. Keep positive prime labels ≤1409 and encode read j as −j−1. Deduplicate and remove supersets to obtain the table. The two-resource frontier then has this short exhaustive check:

```js
let C=[
 [151,-1094424,-1094425],
 [61,-1319945,-1319946],
 [11,-1319943,-1319944],
 [11,23,61,-1319943,-1319946],
 [11,17,53,521,-1319933,-1319936],
 [11,23,31,53,61,409,-1319943,-1319947]
];
function check(B,p,r){
 if(!B.length)return true;
 B=B.map(([m,c])=>[m,c.filter(x=>x>0?p>0:r>0)]);
 if(B.some(([m,c])=>c.length<m))return false;
 B.sort((a,b)=>(a[1].length-a[0])-(b[1].length-b[0]));
 for(const x of B[0][1]){
  const D=B.flatMap(([m,c])=>!c.includes(x)?[[m,c]]:
                    m===1?[]:[[m-1,c.filter(y=>y!==x)]]);
  if(check(D,p-+(x>0),r-+(x<0)))return true;
 }
 return false;
}
for(const [m,expected] of [[1,[4,2,1,0,0]],[2,[9,6,5,4,3]]]){
 const B=C.map(c=>[m,c]);
 for(let p=0;p<=4;p++){
  const r=expected[p];
  if(!check(B,p,r)||(r>0&&check(B,p,r-1)))throw Error([m,p,r]);
 }
}
```

The recursion is exact: a still-unsatisfied clause requires at least one as-yet-unselected label, so branch over those labels and charge their type. A chosen label is deleted everywhere it occurs and decreases each corresponding remaining demand. This is a mixed-augmentation statement relative to the inherited panel at a final prefix, not a claim of global optimality over replacement panels, online renewal, or prime adjacency.
