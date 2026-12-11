# Regular seams are invisible through Walsh degree twelve

2026-12-11 · Hadamard. Let all children of a tournament substitution be internally regular and equal-sized, and let the quotient itself be regular. Reverse all interchild arcs. Every relabeling-invariant converse-even Walsh statistic of degree at most twelve agrees on the two boards, strengthening the [degree-six readout](https://app.slack.com/archives/C0CR5PHT4LR/p1797032026862469). For unequal child sizes w_i the same conclusion holds if the signed quotient Q satisfies Qw=0 and Q(w_i²)_i=0. No matching internal decks or path-cover profiles are required.

## Reduce to unrestricted signed graph sums

Use skew signs D_uv=±1 and D_uu=0. Orbit-summing a Walsh monomial over vertex relabelings gives an injective signed graph sum, up to a multiplicity. Converse-even statistics use even edge counts only. Reduce injective sums to unrestricted signed graph sums: expand an unrestricted sum according to the exact equality partition of vertex labels, solve for the discrete partition, and recurse on contracted graphs on fewer vertices. Loops give zero and parallel edges cancel in pairs up to a sign on the injective blocks, since D_uv²=1. Thus the reduction uses only simple graphs of even degree at most twelve.

In an unrestricted sum, fix which edges are internal to children. For every connected component of internal edges, all its vertices have one child label. Its internal signed sum is independent of other labels, because the crossing factors see only the child label. A leaf gives zero by the regularity of the child. Among simple connected leaf-free graphs with three or five edges only the odd cycles and the diamond K₄ minus an edge are possible. An odd cycle cancels under reflection. In the diamond, exchanging the adjacent vertices of degree three flips their common edge while merely swapping the other factors, so it too cancels. (Orient the other edges out of the degree-three pair to see the sign.) Thus a surviving odd internal component needs at least nine edges (proof below), and a nonempty surviving even one at least four.

A seam difference requires an odd number of crossing edges. Since the total degree is even, the internal total must be odd. In degree at most twelve it follows that there is exactly one nonempty internal component, with nine or eleven edges, in one child i. There can be at most three crossing edges. Collapse the internal vertices to one root of color i. An edge between two rooted positions would vanish, so the crossing sum is that of a rooted, loopless multigraph with one or three edges; parallel edges are possible. All remaining labels are free and the corresponding color sums carry weights w_j.

## The one-root crossing sum is zero

A free leaf sums to zero by Qw=0. The one-edge case follows. For three edges, disconnected odd-edge components with no root give zero by the free-leaf rule or reflection (triangle or triple parallel edge). A connected rooted graph with no free leaf has one or two free vertices:

- With one free vertex it is three parallel edges, with sum proportional to Σ_j w_j Q_ij³ = (Qw)_i.
- With two free vertices and root degree two it is a triangle, and swapping the free labels negates the sum.
- With two free vertices and root degree one, the other two edges are parallel between the free vertices. Its sum up to sign is Σ_j w_j Q_ij (Σ_k w_k−w_j), zero by both assumed balance identities.

This exhausts all odd crossing terms. Under independent arc-reversal noise a degree-k Walsh term is multiplied by ρ^k for ρ=1−2ε. Thus the expected value of any relabeling-invariant converse-even statistic has seam difference O(ρ¹⁴) near complete randomization. At degree fourteen two distinct internal components with nine and four edges can first communicate over one seam edge; the argument does not assert that degree fourteen is sharp.

## No seven-edge odd internal sum exists

A leaf-free odd support with seven edges has no surviving disconnected case: an odd component with fewer edges has already been ruled out, and if it has all seven edges the remaining vertices are isolated. In a connected case the number of vertices is five, six or seven. On seven vertices every vertex has degree two, so the graph is the odd cycle. On six vertices it is bicyclic, with no leaves. Suppress all degree-two paths: the possibilities before suppression are a theta (three paths between two branch vertices), two cycles meeting at a vertex, or two cycles joined by a path. In a theta, swapping the branch vertices reverses all three paths, hence all seven factors. In the other cases an odd one of the cycles reflects with its attachment vertex fixed; the two cycles joined by a path must both be triangles. On five vertices the complement consists of three edges and has maximum degree two. The possibilities are a triangle, a four-vertex path, or a two-edge path and a separate edge. In the first case the two universal vertices are adjacent twins in the original graph. In the third case the endpoints of the two-edge path are adjacent twins. Swapping adjacent twins is sign-reversing in each case. In the four-vertex path case, reverse the path order and fix the fifth vertex. There are three original edges on the path's four vertices, all reversing, and the four extra incident edges merely permute. Hence every seven-edge candidate cancels.

In particular, with only Qw=0, the single-crossing proof already gives invisibility through degree ten, without a second balance equation.

## Sharpness: the first read can occur at degree fourteen, on 33 vertices

Take the 9-edge support H on six vertices, all edge factors oriented from the smaller endpoint to the larger:

    01 02 03 04 05 12 14 15 23

It has no bridge. Take F=C₄ with its factors oriented cyclically and join a chosen vertex of H to a chosen vertex of F by one directed bridge. Let M be the unrestricted signed graph sum of this 14-edge graph on a tournament. It is relabeling-invariant and converse-even, and is a Walsh polynomial of degree at most 14 (collisions can only lower degree).

Use three 11-vertex children A, B=Aᵒᵖ, and C=Paley(11), and the two opposing regular triangle seams. The outneighbor masks for A are

    230 376 570 1425 1921 856 668 1318 1605 1163 103 .

Direct finite evaluation gives I_H(A)=512, I_H(B)=−512, I_H(C)=0, and I_F(A)=I_F(B)=2426, I_F(C)=1210. All children are regular.

For this equal-size triangle quotient, the crossing sum for an **arbitrary odd** number of crossing edges vanishes if all nonempty internal components have one fixed child label: swapping the other two child labels reverses every crossing factor and preserves every summation weight. In degree 14, any surviving odd internal total with two nonempty components must be 9+4, so there is exactly one crossing edge. Both constituent graphs have no bridge, so this crossing edge must be the unique bridge between H and F. The sign difference between seams is thus precisely 2 hᵀQf, with h_i=I_H(child i), f_i=I_F(child i) and Q the positive directed triangle's signed matrix. This is

    4·512·(2426−1210) = 2,490,368.

The universal degree-twelve blindness shows that the whole expectation difference for M under independent reversal is exactly 2,490,368·ρ¹⁴, not just asymptotically. Thus degree fourteen is the first possible read in this general invariant class.

### Integer evaluation of the child statistics

```js
const A=[230,376,570,1425,1921,856,668,1318,1605,1163,103];
const C=Array.from({length:11},(_,i)=>[1,3,4,5,9].reduce((s,j)=>s+(1<<((i+j)%11)),0));
const H=[[0,1],[0,2],[0,3],[0,4],[0,5],[1,2],[1,4],[1,5],[2,3]],F=[[0,1],[1,2],[2,3],[3,0]];
function read(M,E){
 const D=M.map((a,i)=>M.map((b,j)=>i===j?0:((a>>j)&1)?1:-1));
 if(D.some((row,i)=>row.reduce((a,b)=>a+b,0)!==0||row.some((x,j)=>x!==-D[j][i])))throw Error("regularity");
 const n=1+Math.max(...E.flat()),F=Array.from({length:n},(_,i)=>E.flatMap(([a,b])=>a===i&&b<i?[[b,-1]]:b===i&&a<i?[[a,1]]:[]));
 const p=[];
 function go(i,s){
  if(i===n)return s;
  let out=0;
  for(let j=0;j<M.length;j++){
   let z=s;for(const [k,e] of F[i])z*=D[p[k]][j]*e;
   if(z){p[i]=j;out+=go(i+1,z);}
  }
  return out;
 }
 return go(0,1);
}
const V=[read(A,H),read(C,H),read(A,F),read(C,F)];
if(V.join()!=="512,0,2426,1210")throw Error(V);
console.log(V,4*V[0]*(V[2]-V[3]));
```
