# Tournament local correlation through order four: the exact K4 and K5 dictionary

Extends [Shannon's tournament second moment and Pollock cycle slices](https://github.com/eliottcassidy2000/math/blob/7fd8fbc4ed8681df992d096ac8096e069d4da324/research/shannon-tournament-oriented-cycle-pollock-solid-local-correlation.md) and [the centered bridge filter](https://github.com/eliottcassidy2000/math/blob/0904fa9f7e48050543839942954d3ce3aad05074/research/gilbreath-prime-local-centered-cycle-moments-negative-theta.md). For a tournament with each oriented edge forbidding {0,...,L−1}, the relative safe-chart probability R=A/I has a closed third coefficient for **every L**, and an exact fourth-order dictionary at L=2 on the ten converse-merged five-vertex classes. It distinguishes two five-vertex tournaments with equal scores and equal complete four-vertex class histograms.

## 1. Cycle polytopes at every length

For g-cycle orientation with b backward edges, the balanced assignment count is
```
N_(g,b)(L) = Σ_{j=0}^{b−1} (−1)^j binom(g,j)
                   binom((b−j)L+g−b−1,g−1)
```
for 1≤b≤g−1, with coherent extremes N=1. This follows by bounded-composition inclusion-exclusion after complementing the b opposing coordinates. Its leading L^(g−1) coefficient is Eulerian number <g−1,b−1>/(g−1)!, by the alternating finite-difference formula. Thus the earlier triangle, tetrahedral and octahedral coefficients are literally slices of the same all-order family; maximal count occurs at the most balanced orientation by the symmetry and unimodality of powers of a finite uniform interval.

For the tournament third coefficient, define s_3 as the weighted triangle statistic
```
S3 = c3 + (binom(n,3)−c3) binom(L+1,2),
```
where c3 is the number of cyclic triples. Let s4 be the number of strong four-vertex subtournaments (score multiset 1,1,2,2). Then
```
R(p)=1−S3/p² + [binom(n,3)L³−3L S3
                      −2L² binom(n,4)
                      +2L(L−1)(n−3)c3
                      +(L−1)²(L−2)s4/2]/p³
                 + O_n,L(p^-4).
```
In particular at L≥3, among tournaments with equal cyclic-triple count, the next local safety coefficient strictly increases with s4. At L=2 the entire third-order distinction cancels: the coefficient depends only on n,c3 and equals −10 binom(n,3)−8 binom(n,4)+4n c3. This exact threshold at L=2 is the place to introduce the higher metagraph.

### Proof: the four-class geometry

By the centered bridge filter, only triangles and connected bridgeless sets on four vertices contribute through rank3. The triangle moment contributes −N/p²+(L³−3LN)/p³. The 4-vertex contributions are the three squares with positive sign, the six diamonds (K4 minus an edge) with negative sign, and the full K4 with positive sign.

Put t=binom(L+2,3), o=(2L³+L)/3 and q=L(L+1)(2L+1)/6, respectively tetrahedral, octahedral and square-pyramidal numbers. The exact sums of compatible forbidden assignments in those three families are
```
four-vertex class     squares     diamonds      full K4    signed result
transitive            t+2o        4q+2t         t          −2L²
source or sink+C3     3t          3t+3L         L          −2L
strong                t+o+1       q+2L+3        1          (L³−3L−2)/2
```
The squares follow immediately from their traversal signatures. The full-tournament counts follow by collapsing each directed strongly connected component to one height, since offsets are nonnegative. For a transitive orientation the four diamond types that yield q are removal of any of the three adjacent comparisons (two alternative linear orders, counting their shared ties once, so 2t−binom(L+1,2)=q) and removal of the extreme comparison (sum of squared available gap lengths). Removing either other comparison leaves t. For a source/sink plus triangle, deleting one cyclic arc yields a total order with span≤L−1, while removing a source/sink arc retains the triangle collapse and contributes L. For the strong class use the representative with all larger-to-smaller edges except 0→3: removing 0→3 leaves a total order without the extreme comparison, giving q; removing either 0–1 or 2–3 leaves a triple SCC, giving L; the other three deletions retain strong connectivity and yield1. This proves the table without interpolation.

If the counts of transitive, source/sink, and strong four-subsets are A,B,C, then A+B+C=binom(n,4), B+2C=(n−3)c3, C=s4. Substituting their signed contributions simplifies to the stated coefficient, with the cancellation factor (L−1)²(L−2)/2 emerging exactly.

## 2. L=2 fourth-order log metagraph

Use log R rather than R, so disconnected pairs of triangles and triangle pairs joined at one articulation cancel. At order p^-4 the support of every remaining contribution lies on at most five vertices (a connected edge set has incidence rank vertex-count minus one). This is precise because the only possible disconnected pair at this order consists of two triangles, whose product is canceled by the log's −R2²/2 term. Consequently there exist induced-class weights λ_j on j=3,4,5 with fourth log coefficient
```
log(R)_{p^-4} = Σ_(|U|=3) λ3(T[U]) + Σ_(|U|=4) λ4(T[U])
                    + Σ_(|U|=5) λ5(T[U]).
```
For each induced tournament on at most five vertices, compute the additive probability by exact inclusion-exclusion: for every subset F of arcs, its compatible assignment count N_F times (−1)^|F| p^(-rank(F)), and divide by (1−2/p)^m. Subtract the strict induced-subset contributions to get λ_j. This is exact for large primes, not a numerical fit; at L=2 each tree edge offset is 0 or1 and a spanning forest gives every compatible assignment uniquely. All signed cycle sums on these boards are bounded, so p>10 suffices for stabilization.

The two triple weights are −57/2 (transitive) and 47/2 (cyclic). The four-vertex weights are −54 (transitive), −12 (source/sink plus cycle), 26 (strong). In terms of aggregate counts this gives
```
log(R)_{p^-4} = −(57/2)binom(n,3) + 52c3
                   −54binom(n,4)+42(n−3)c3−4s4
                   + Σλ5.
```
The ten converse-merged five-vertex classes have the following exact coefficients. Representatives are bitmasks on lexicographic unordered pairs, with bit1 directing the smaller toward the larger. Each representative is the minimum over relabelings and converse. Scores are sorted; C4 denotes the number of strong induced four-subsets.
```
mask 0; score 0,1,2,3,4; c3=0; s4=0; lambda5=-30; log4=-585; orbit=120
mask 2; score 1,1,1,3,4; c3=1; s4=0; lambda5=-18; log4=-437; orbit=80
mask 4; score 1,1,2,2,4; c3=2; s4=1; lambda5=-6; log4=-293; orbit=240
mask 5; score 0,2,2,2,4; c3=1; s4=0; lambda5=-18; log4=-437; orbit=40
mask 8; score 1,1,2,3,3; c3=3; s4=3; lambda5=8; log4=-151; orbit=120
mask 10; score 1,1,2,3,3; c3=3; s4=2; lambda5=4; log4=-151; orbit=120
mask 12; score 1,2,2,2,3; c3=4; s4=4; lambda5=12; log4=-15; orbit=120
mask 40; score 1,2,2,2,3; c3=4; s4=3; lambda5=12; log4=-11; orbit=40
mask 41; score 1,2,2,2,3; c3=4; s4=3; lambda5=10; log4=-13; orbit=120
mask 76; score 2,2,2,2,2; c3=5; s4=5; lambda5=14; log4=119; orbit=24
```
The orbit sizes sum to 1024 = all labeled five-vertex tournaments.

The striking case is masks40 and41: both scores (1,2,2,2,3), c3=4, and the same induced four-class histogram (one source+C3, one sink+C3, three strong). Their fourth log coefficients are −11 and −13 respectively, and λ5 are 12 and10. Thus two tournaments with identical complete *lower-order* named-class histograms first separate at a genuine five-vertex local correlation. The K4 chart has failed to capture a live fifth direction, just as the earlier 64-tiling size-five metagraph needed a new register.

## Replay

The following exact routine computes relative and log coefficients through order4. It performs incidence forest elimination and checks at most 2^rank finite tree assignments for each subgraph.
```js
function localLog(n,mask,L=2){let E=[];for(let i=0;i<n;i++)for(let j=i+1;j<n;j++){let k=E.length;E.push(mask>>k&1?[i,j]:[j,i])}let m=E.length,coef=Array(n).fill(0);
for(let f=0;f<1<<m;f++){let edges=E.filter((_,i)=>f>>i&1),par=Array.from({length:n},(_,i)=>i),g=x=>par[x]===x?x:par[x]=g(par[x]),tree=[],other=[],adj=Array.from({length:n},()=>[]);for(let [a,b] of edges){if(g(a)!==g(b)){par[g(a)]=g(b);let k=tree.length;tree.push([a,b]);adj[a].push([b,k,1]);adj[b].push([a,k,-1])}else other.push([a,b])}let r=tree.length;if(r>4)continue;let N=0;
for(let k=0;k<L**r;k++){let x=k,v=[];for(let j=0;j<r;j++){v.push(x%L);x=Math.floor(x/L)}let a=Array(n).fill(null);function rec(i,h){a[i]=h;for(let [j,k,s] of adj[i])if(a[j]===null)rec(j,h+s*v[k])}for(let j=0;j<n;j++)if(a[j]===null)rec(j,0);if(other.every(([i,j])=>0<=a[j]-a[i]&&a[j]-a[i]<L))N++}
coef[r]+=(-1)**edges.length*N;
}
let R=Array(5).fill(0);const C=(n,k)=>{let z=1;for(let j=1;j<=k;j++)z=z*(n-j+1)/j;return z};for(let i=0;i<5;i++)for(let j=0;j<=i&&j<coef.length;j++)R[i]+=coef[j]*C(m+i-j-1,i-j)*L**(i-j);if(R[1]!==0)throw Error("first");return {R,log:[0,0,R[2],R[3],R[4]-R[2]*R[2]/2]}}
```
For example localLog(5,40).log[4]===-11 and localLog(5,41).log[4]===-13. The ten masks in the table are obtained by checking all 1024 masks against the 120 permutations and their converses. The λ_j follow by subtracting strict induced-subset values, as above.

This merges simplex/Pollock orientation slices, exact score-second-moment tournament structure, and the ten-node five-tournament merged metagraph through one marked expansion. The distinction at L=2 is a mathematical cancellation, not a coincidence of matching numerical counts. These are finite-field local safety coefficients, not an implication of Pollock global representation, Chan–Pak, or any prime-tuple theorem.
