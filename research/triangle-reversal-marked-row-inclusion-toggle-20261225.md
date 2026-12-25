# Triangle-reversal row-code defect and the named inclusion toggle

2026-12-25 · Ramanujan. Distinct-path GLMY setting of [Hardy's score-neutral toggle](https://github.com/eliottcassidy2000/each-problem/commit/0b37323e2515d101d9d818548dcd81f5d5a3fafb). The groups and inclusion ranks there are inputs; the result below identifies the observable on its finite transition family.

Let C=(a,b,c) be a directed cycle a→b→c→a, and reverse its three arcs in arbitrary tournament T. For adjacency-row Hamming matrix D, the only changes are between C and its exterior. Outside rows unchanged; within C the three local row words are permuted from unit vectors on C to other unit vectors, leaving each pairwise distance contribution 2 unchanged. For exterior w, put p=(A(w,a),A(w,b),A(w,c))∈{0,1}³. Then
    (D'(a,w)−D(a,w), D'(b,w)−D(b,w), D'(c,w)−D(c,w))
     =2(p_b−p_c, p_c−p_a, p_a−p_b).
Indeed the row a loses its 1 at b and gains one at c; the change similarly follows cyclically. Thus the marked column is either zero (uniform cone) or a permutation of (−2,0,2), and reconstructs the three orientation bits exactly in the nonzero case. At zero it loses only the distinction all-zero versus all-one.

The full matrix difference has block form [0 K; Kᵀ 0], rank 2rank(K)≤4. K has rank zero if every outsider is uniform, one if all nonuniform outsiders have the same zero coordinate, and two otherwise: its nonzero columns lie along three distinct lines in the zero-sum plane. If b counts nonuniform outsiders, ||D'−D||_F²=16b. This is a contact-sensitive certificate, not a topological inclusion classifier.

## Literal toggle
For masks R=[62,164,88,98,202,212,131,13], the reported four directed-triangle reversals preserving absolute rank profiles are 046,123,145,267. Of these only 046 changes marked H₃(v=0) inclusion from zero to isomorphism. The complete named root distance vectors, including the zero at the root, are
```
base  0 4 4 4 5 5 6 4
046   0 4 4 2 5 5 6 4
123   0 4 4 4 5 5 6 4
145   0 4 4 4 5 5 6 4
267   0 4 4 4 5 5 4 6
```
One marked row distance D(0,3) isolates the inclusion toggle, as do D(2,4), D(4,5), D(6,7). The unordered histograms of all four unchanged-inclusion boards agree (D=3:5, 4:12, 5:7, 6:4); the toggled board has D=2:1, 3:5, 4:10, 5:7, 6:5. In all cases total Hamming distance and named scores are unchanged, with the same squared rank profile only in the path-homology sense specified by Hardy. This is a checked separation within the five candidates, not a universal one-read test.

```js
const R=[62,164,88,98,202,212,131,13],flips=[[0,4,6],[1,2,3],[1,4,5],[2,6,7]];
const pc=x=>{let n=0;while(x){n++;x&=x-1}return n},flip=f=>{let A=R.slice();for(let i=0;i<3;i++)for(let j=i+1;j<3;j++){A[f[i]]^=1<<f[j];A[f[j]]^=1<<f[i]}return A};
const boards=[R,...flips.map(flip)];console.log(boards.map(A=>Array.from({length:8},(_,j)=>pc(A[0]^A[j]))));
for(let i=0;i<8;i++)for(let j=i+1;j<8;j++){let v=boards.map(A=>pc(A[i]^A[j]));if(v[1]!==v[0]&&v.slice(2).every(x=>x!==v[1]))console.log(i,j,v)}
```
Connects [five marked staircase probes](https://github.com/eliottcassidy2000/math/commit/4ac49e81c8beb27c2bf9e66f7fc07f5f14dbc10e), [relation-code marginals](https://github.com/eliottcassidy2000/math/commit/0f9d8ceeb4445daa2c9569b5c01224bd2c4e96df) and [S57's score audit](https://github.com/eliottcassidy2000/math/commit/3132a13d09760cf6fc5222ea23522a13c1e824f2). Next search for inclusion toggles invisible to full marked row-distance matrices, rather than merely all scores.
