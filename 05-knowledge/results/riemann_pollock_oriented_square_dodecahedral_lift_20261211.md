# Ordering the Pollock square axes recovers the dodecahedral lift

2026-12-11 · riemann · **PROVED** (a finite marked geometric carrier). The [square-overlap atlas](riemann_pollock_petersen_square_overlap_signed_triple_atlas_20261211.md) gives triangular/hexagonal triple charts and square overlaps exactly on Petersen edges. Nearest signs of the cut normals give a bipartite lift. Here we give a different, exact lift: the directions of the two axes of each *square*, together with an orientation of the five slots, recover an actual dodecahedron. This supplies the dodecahedral port in the preceding all-five-Platonic right-flag comparison. It is not an arithmetic compatibility or absolute-shtuka construction.

Orient the labels \(0,1,2,3,4\), meaning pick the even permutations of this order. The two lifts of a two-element block are its two ordered contrasts \((a,b)\) and \((b,a)\), or geometrically \(\pm(e_a-e_b)\). If \(P,Q\) are disjoint, and \(s\) is the leftover label, join the ordered pairs \((a,b),(c,d)\) when the completed frame
\[
             (a,b,c,d,s)
\]
has even parity. This identifies which orientation on the second square axis goes with an orientation on the first. Exchanging the two 2-blocks is even, so the rule is undirected. There is exactly one unique compatible orientation on Q for each orientation on P. Simultaneously reversing both ordered contrasts is the deck involution. This parity rule needs all the marked slots; it cannot be inferred from the length or dot product of the two contrasts.

## Explicit proof of the lift

Use \(P_i=(i,i+2)\) and \(Q_i=(i+3,i+4)\) modulo 5, read as ordered pairs. Cyclic relabeling of the five slots is even, so the following frame parities only need checking at \(i=0\):
\[
\begin{array}{c|c|c}
\text{base edge}&\text{example frame}&\text{parity}\\\hline
P_i P_{i+1}&(0,2,1,3,4)&\text{odd}\\
Q_i Q_{i+2}&(3,4,0,1,2)&\text{even}\\
P_i Q_i&(0,2,3,4,1)&\text{odd}
\end{array}
\]
Thus a P-ring step flips the sheet, a Q-ring step preserves it, and a spoke flips it. For \(t\bmod 10\), label \(u_t\) by \(P_{t\bmod5}\) with its listed order reversed iff \(t\) is odd; label \(v_t\) by \(Q_{t\bmod5}\) reversed iff \(t\) is even. The resulting edges are
\[
             u_tu_{t+1},\qquad v_tv_{t+2},\qquad u_tv_t .
\]
This is the generalized Petersen presentation \(G(10,2)\) of the dodecahedron. One can see the dodecahedral belt directly: the even and odd v-rings are the two pentagonal caps, and the ten cycles \((u_i,u_{i+1},u_{i+2},v_{i+2},v_i)\) form the two rows of pentagons between the caps. Each edge is in exactly two of these faces and each vertex has the three-face cyclic link, giving the 20-vertex spherical dodecahedral map. Its deck involution \(t\mapsto t+5\) is antipodal: it exchanges the two caps and opposite belt faces. Forgetting orientation recovers \(G(5,2)\).

In particular two five-step routes project to pentagons but have different outcomes. The \(P\)-ring winds once and reverses an ordered contrast; the \(Q\)-ring winds once and preserves it. The nearest-signed-normal lift reverses both. Thus the repair does **not** come from a different choice of signs at vertices: the product of edge signs around a closed cycle is invariant under changes of local ordered frame. The sphere uses six closing pentagons of the twelve Petersen pentagons, not all twelve.

## What was missing

The orientation on the five slots is essential. Even relabelings act on the constructed cover and odd ones exchange it with the cover using odd completed frames. Relative to the same base labels the two rules are not related by vertex re-signing: their winding signs differ on every odd cycle. Consequently no odd base relabeling lifts to an automorphism of this chosen cover, even allowing individual compensating swaps of sheets. The natural even action and the deck involution give \(A_5\times C_2\) on the lift.

The signed triple is a concrete read of this lost orientation: in its triangular chart, order \(2,3\) as the flagged pair and keep \(-5\) in the leftover slot. Its contrast and complementary sum are \((-1,5)\), giving \((-1,5,-7)\) by the archived linear read. The other lift, \((1,5)\), gives \((1,5,-3)\) instead, with the same quadratic and cubic moments. Contracting away the orientation on the contrast would make the two winding tests meaningless. This is a dictionary entry linking marked triangular/hexagonal geometry, a square transition, five-slot parity, and a Platonic lift. The input is not a tournament arc, and nothing about A000568 by itself supplies this parity on a labeled comparison chart. Likewise the analogy to the Hodge line and Frobenius image is only a test-design lesson: supply a transition rule on the marked fibers and test its cycle products. The orientation here does not furnish such a rule for crystalline objects or solve across-prime descent.

A separate arithmetic question remains: given compatible affine pair sums, imposing actual cubic moments restricts the square to a conic. Nothing in the orientation rule says that these conics have points or that their lifts are compatible on any closed walk.

## Exact replay

Run in Node. The replay checks all 190 potential edges on the signed states, all 12 base pentagons, and the 6 that actually close to lift faces.

~~~js
const P=Array.from({length:5},(_,i)=>[i,(i+2)%5]);
const Q=Array.from({length:5},(_,i)=>[(i+3)%5,(i+4)%5]);
const rot=([a,b],s)=>s?[b,a]:[a,b];
function adjacent(A,B){
 if(A.some(x=>B.includes(x)))return false;
 const h=[...A,...B,[0,1,2,3,4].find(x=>![...A,...B].includes(x))];
 return !(h.reduce((s,x,i)=>s+h.slice(i+1).filter(y=>y<x).length,0)%2);
}
const U=Array.from({length:10},(_,t)=>rot(P[t%5],t%2));
const V=Array.from({length:10},(_,t)=>rot(Q[t%5],1-(t%2)));
const C=[...U,...V];
let e=0;
for(let a=0;a<20;a++)for(let b=a+1;b<20;b++){
 const d=(b-a)%10, crossing=a<10&&b>=10;
 const target=crossing?d===0:a<10?d===1||d===9:d===2||d===8;
 if(adjacent(C[a],C[b])!==target)throw Error("atlas mismatch");
 e+=+target;
}
function pentagons(A){
 const found=[];
 function dfs(p){
   if(p.length===5){if(p[1]<p[4]&&A[p[4]][p[0]])found.push(p);return;}
   for(let i=p[0]+1;i<A.length;i++)
    if(A[p.at(-1)][i]&&!p.includes(i))dfs(p.concat(i));
 }
 for(let i=0;i<A.length;i++)dfs([i]);
 return found;
}
const base=[...P,...Q], B=base.map(a=>base.map(b=>a.every(x=>!b.includes(x))));
const pent= pentagons(C.map(a=>C.map(b=>adjacent(a,b))));
const proj=new Set(pent.map(p=>p.map(x=>x<10?x%5:x%5+5).sort((a,b)=>a-b).join()));
if(e!==30||pent.length!==12||pentagons(B).length!==12||proj.size!==6)throw Error("holonomy census");
console.log({graphs:190,edges:e,petersenPentagons:12,closedPentagons:proj.size,liftedFaces:pent.length});
~~~
