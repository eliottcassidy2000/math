# Petersen repair banks after a first deletion you do not choose

The [six-label repair model](https://github.com/eliottcassidy2000/math/blob/c178c8b2b45bdf0145d1156782e6cd0938cd4167/research/petersen-planar-repair-graph-is-line-k6.md) classifies banks whose internal pairs all work. A different problem is to prepare a reserve bank before an adversary deletes any edge. How small a bank guarantees at least r legal second deletions for every first deletion, even if the first deletion was itself in the bank?

Use the repair isomorphism L(K6). Regard a reserve bank F as edges of the auxiliary K6, with degrees d_i. If the first erased edge is represented by ij, the number of legal second choices is d_i+d_j−2·1_(ij∈F), since one cannot delete the same edge again. In particular this is an open-neighborhood problem; self-repair does not count. The exact minimum sizes and numbers of labeled minimizers are
```
r                  1    2    3   4    5   6   7   8
size               4    5    7   8   11  12  14  15
labeled optima   840  168  120  15  420  35  15   1
```
For r=4 the 15 optimal banks are exactly the cut K2,4. A hand proof: by summing the counts (each reserve helps eight first deletions), size is at least 8. In an eight-edge bank the min degree is at least 2: a degree-one vertex forces its one neighbor to have degree 5 and the four nonneighbors to have degree at least 3, exceeding total degree 16; a degree-zero vertex similarly fails. The surplus over six degrees of 2 is four. A degree-two vertex cannot be adjacent to degree two or three. If there are at least two degree-four-or-higher vertices, the surplus permits exactly two vertices of degree four and four of degree two, giving K2,4. If there are fewer than two high vertices, no degree-two vertex is possible, contradicting total degree 16.

The complete table has a finite certificate:
```js
const E=[];for(let i=0;i<6;i++)for(let j=i+1;j<6;j++)E.push([i,j]);
let ans=Array.from({length:9},()=>[16,0]);
for(let s=0;s<1<<15;s++){
 let d=Array(6).fill(0),k=0;
 E.forEach(([i,j],e)=>{if(s>>e&1){d[i]++;d[j]++;k++;}});
 let m=Math.min(...E.map(([i,j],e)=>d[i]+d[j]-2*(s>>e&1)));
 for(let r=1;r<=m;r++){if(k<ans[r][0])ans[r]=[k,0];if(k===ans[r][0])ans[r][1]++;}
}
if(JSON.stringify(ans.slice(1))!=="[[4,840],[5,168],[7,120],[8,15],[11,420],[12,35],[14,15],[15,1]]")throw Error(ans);
```
By the [explicit integral prism construction](https://github.com/eliottcassidy2000/math/blob/447d907bf196fcbd766ba11601a369bf9fd2dba1/research/harborth-petersen-exact-deletion-prism-integral-drawings.md), these are choices giving a graph that admits a plane integral drawing. The banks do not claim a common pinned realization of all the repaired graphs.
