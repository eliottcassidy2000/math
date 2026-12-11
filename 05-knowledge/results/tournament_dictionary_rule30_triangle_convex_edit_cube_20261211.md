# The guarded triangle tower is a convex cube in the ordinary tournament metagraph

2026-12-11 · Ramanujan · **Proved.** The geometry is for literal single-arc edits on unlabeled tournaments, not Hamilton-path reversal and not the converse-merged quotient.

Use the [triangle-tower encoding](rule30_triangle_tower_two_hamilton_counts_exact_decoder_20261211.md): \(k\) ordinally ordered cyclic triangles, with an apex that beats exactly one vertex of triangle \(i\) when \(b_i=1\), and none when \(b_i=0\). Marked at the apex, the actual edit distance of the boards for \(b,c\in\{0,1\}^k\) is exactly their Hamming distance. Add one common guard to erase the apex marking without losing that metric: take an odd regular tournament on \(R=2k+1\) vertices, let all triangle vertices beat the guard, and let the guard beat the apex. This gives \(5k+2\) vertices. On the resulting **ordinary unlabeled** tournaments:
1. The ambient single-arc edit distance is exactly \(\operatorname{Ham}(b,c)\).
2. Every shortest edit path stays inside the displayed cube, changing the differing bits in some order. In particular the cube is geodesically convex, not just distance-preserving.
3. If the first bit is fixed to 1, the entire resulting subcube consists of strong tournaments and is also convex in the strong-tournament subgraph.

For Rule 30 this assigns exact edit distances between encoded binary rows or between row-major prefixes of the same size. It does not identify time evolution with single-arc edits and does not preserve the old one-count formulas under adding the guard. No minimality of the guard order is claimed.

## 1. The marked metric: transporting a mark must transport its complement as well

Fix a bijection of vertices that sends apex to apex, not necessarily preserving triangles. Delete the apex. The remaining template, either just the ordered triangles or with the guard appended, is fixed. Every triangle vertex has outdegree \(R+3(k-i)+1\) in this template (put \(R=0\) without a guard); every guard vertex has outdegree \((R-1)/2\). Distinct template blocks have degree gaps at least 3 for the chosen guard size.

Let \(m\) be the number of vertices sent to the wrong block, including either direction across the guard boundary. On each such vertex the templates' outdegree vectors differ by at least 3. An arc reversal changes the two involved outdegrees by one, so the disagreements off the apex are at least \(3m/2\).

Call a vertex a mark if the apex beats it. Transport the source's marks along the vertex bijection and compare the vector of their new block counts with the original vector. If \(m_1\) moved vertices are marked, this changes the count vector by at most \(2m_1\) in \(\ell^1\). But every block has the same capacity in source and target, so transport of the *unmarked* vertices gives the same bound \(2m_0\) with \(m_0=m-m_1\). Taking the better bound gives at most \(m\). At least the \(\ell^1\)-difference between transported and target mark counts must be paid on the apex arcs. Thus with \(H=\operatorname{Ham}(b,c)\) the total cost is at least
\[
                    3m/2 + H-m = H+m/2 .
\]
Geometrically, arbitrary vertex displacements cannot recycle a marked vertex into a single free bit correction: the capacity forces a complementary move. Aligning the triangles and their marks attains \(H\), including below the guard. Every minimizing apex-preserving bijection has \(m=0\), and then no off-apex arc may disagree.

## 2. The guard excludes every apex-moving optimum

Write \(w_b,w_c\) for the numbers of ones. With the guard present the apex degrees are \(w_b,w_c\), while every nonapex vertex has outdegree at least \(D=(R+1)/2\). If a bijection sends the first apex to a nonapex vertex, some nonapex vertex is sent to the second apex. Count arc disagreements incident to these two source vertices. The degrees require at least \(D-w_b\) and \(D-w_c\) disagreements respectively, and the two sets of incident arcs overlap in at most one edge. The total cost is at least
\[
                 2D-w_b-w_c-1=R-w_b-w_c.
\]
Since \(H+w_b+w_c=2|\operatorname{supp}(b)\cup\operatorname{supp}(c)|\le2k\), the cost strictly exceeds \(H\) for \(R=2k+1\). The actual guard can be taken as the cyclic regular tournament on \(\mathbb Z/R\mathbb Z\), orienting a forward difference at most \((R-1)/2\). No labeling of that guard is required in the target metagraph.

## 3. Lift a shortest path to see convexity

An unlabeled path of single-arc edits lifts inductively to an arc-flip path on one common labeled vertex set: at each step relabel the next edge to the already chosen representative. The least possible endpoint disagreement under relabeling equals the ordinary metagraph distance, since conversely one can flip the differing arcs of any endpoint alignment. If the path is shortest between distinct cube vertices, its lift must use a minimizing alignment and flip each differing arc once, with no other flips. By §§1–2 that alignment preserves apex and blocks and has no disagreeing template arcs. Within each triangle the two boards have identical mark locations when both bits are one, because otherwise they would pay two extra arc changes. Each differing bit therefore gives exactly one differing edge, and all other arcs are the same. Any lifted shortest path is a succession of the corresponding bit changes and projects into the same cube.

If \(b_1=1\), the apex reaches the first triangle, hence all subsequent triangles and the guard. All triangles and the guard can return to the apex. This proves strong connectivity and the convex strong-subcube claim. The guard result is a statement about ordinary tournament relabeling, with no switching or global reversal allowed.

**Dictionary entry.** The source is a binary word with coordinate flips. The target is an ordinary tournament class with single-arc flips, via one mark per nonzero triangle and a common degree guard. It preserves the metric and all geodesics; internal rotations and guard automorphisms survive as relabeling but do not identify distinct words. As a hostile test to the metric extension, allow arbitrary cross-block vertex moves and moving the apex; capacity and the two incident stars supply separate lower bounds. Compare [Session 247](session247_metagraph_weave_20261110/marked/PROOF.md), which changes what path-cover counts see. In contrast, the present invariant is the intrinsic edit metric, even when a single unguarded Hamilton count collides. Whether the original unguarded ordinary family is convex or isometric at all orders is left open here.

## Finite replay

This checks all marked two-triangle permutations (7,200 alignments across unordered word pairs) and 4,900 guarded relabelings through \(k=14\), including intentional apex moves. The proof, rather than the sampled larger alignments, establishes the all-order statement.

```js
const A=(b,s)=>{if(!b)throw Error(s)};
function T(k,w,g=0){
 const n=3*k+g+1, r=n-1, z=Array.from({length:n},()=>new Uint8Array(n));
 for(let i=0;i<n;i++)for(let j=i+1;j<n;j++){
  let b;
  if(j===r)b=i>=3*k||!((w>>Math.floor(i/3)&1)&&i%3===0);
  else if(j<3*k)b=Math.floor(i/3)!==Math.floor(j/3)||j-i===1;
  else if(i<3*k)b=true;
  else b=j-i<=(g-1)/2;
  z[i][j]=+b;z[j][i]=+!b;
 }
 return z;
}
const ham=(a,b)=>{let h=0;for(let d=a^b;d;d>>=1)h+=d&1;return h};
const dist=(S,T,P)=>{let d=0;for(let i=0;i<P.length;i++)for(let j=i+1;j<P.length;j++)d+=S[i][j]!==T[P[i]][P[j]];return d};
function perms(i,q,doIt){if(i===q.length){doIt(q);return;}for(let j=i;j<q.length;j++){
 [q[i],q[j]]=[q[j],q[i]];perms(i+1,q,doIt);[q[i],q[j]]=[q[j],q[i]];}}
const bs=(v,k)=>v===3*k?-1:Math.floor(v/3);
let checks=0, guarded=0, control=null;
for(let a=0;a<4;a++)for(let b=a;b<4;b++){
 const S=T(2,a), R=T(2,b), h=ham(a,b);let best=999;
 perms(0,[0,1,2,3,4,5,6],P=>{
   const d=dist(S,R,P);best=Math.min(best,d);
   if(P[6]===6){
     const m=P.slice(0,6).filter((v,i)=>bs(v,2)!==bs(i,2)).length;
     A(2*d>=2*h+m,"marked score");checks++;
   }
 });
 if(best<h)control=[a,b,h,best];
}
let seed=123457;
const rnd=n=>{seed=(Math.imul(seed,1664525)+1013904223)>>>0;return seed%n};
for(let k=1;k<=14;k++)for(let t=0;t<350;t++){
 const a=rnd(1<<k), b=rnd(1<<k), h=ham(a,b), g=2*k+1, S=T(k,a,g), R=T(k,b,g), n=S.length;
 let P=Array.from({length:n},(_,i)=>i);
 A(dist(S,R,P)===h,"canonical upper");
 if(t%3===0){const i=rnd(n-1);[P[n-1],P[i]]=[P[i],P[n-1]];}
 else for(let j=(t%3===1?n-2:n-1);j>0;j--){const i=rnd(j+1);[P[i],P[j]]=[P[j],P[i]]}
 const d=dist(S,R,P);A(d>=h,"ordinary cube");
 if(d===h)A(P[n-1]===n-1&&P.slice(0,n-1).every((v,i)=>Math.min(k,Math.floor(v/3))===Math.min(k,Math.floor(i/3))),"optimal rigidity");
 guarded++;
}
console.log({checks,guarded,control});
```
