# Erdős 151: the widened diamond's mixed octahedral shadow has a simultaneous six-star repair
2026-12-22. **This completes the widened unpinched-diamond removal.** It agrees with the [independent extended mixed-shadow atlas](https://github.com/eliottcassidy2000/math/commit/c66e44163096b784404a6c08b7b5e8351f98a905). It combines the [exact widened four-star residue](https://github.com/eliottcassidy2000/math/blob/2633327f3fc31110a8c4bf86cd7300c136776e0c/research/kaczynski-erdos151-degree-nine-widened-diamond-octahedral-shadow.md) with a different six-vertex extension argument from [Hadamard's independent normal-shadow proof](https://github.com/eliottcassidy2000/math/blob/31293d52b2d8bb229f20110fc577a2a7b1ac323d/research/hadamard-erdos151-mixed-page-octahedron-six-star-universal-repair.md). Here both additional middle X–Y edges, with arbitrary independent frozen colors, are admitted. The general max-degree-nine and unrestricted conjectures remain open.

## 1. Precisely the failed residue
In the widened compiler, every failure (including high-flag cases 01,10,11) has the same graph: middle vertices u,v; wings a,b; omitted cross-star ports x in X and y in X'. Here x,y are **normal** ports at their middles (indices 1 or 2 rather than the special X0 port), and have page four at both wings. The masked cross graphs in the four labeled variants have high-port masks 18,34,20,36, respectively, never marking the special index 0 of either triple. The shadow induced by {u,v,a,b,x,y} is K(2,2,2), with opposite pairs {a,b},{u,y},{v,x}. It may have lower-page interior edges, unlike the previously removed all-high octahedron.

Because x is a normal port at u, the edge ux has exactly three pages: triangles uxa,uxb,uxz_u, where z_u is u's extra outer center. Similarly vy has exactly three pages with z_v. At each wing the exterior link after deleting all six shadow vertices is the star with center z_a (or z_b) and four remaining X/X' arms. Every common outside neighbor of a wing and another removed vertex is one of these arms, never its center. This follows from the exact double-star geometry: the wing center z_a misses x and y and has no edge to u or v.

## 2. The two normal ports have bipartite reduced links
In L_x the two high sites a,b are false twins, each with neighborhood N={u,y} plus the two remaining X' ports. Their degrees are four. N is independent. The remaining set R has at most three vertices; none can attach to a or b, whose degrees are exhausted. If R had at most one edge, separating N from {a,b}∪R would give a bipartition with at most one bad edge, contradicting the initial universal peel. Therefore R has exactly three vertices inducing a path P3. (The same argument holds at y.)

After deleting the six shadow vertices the link at x consists of the two surviving X' ports, independent, plus that induced P3. It is triangle-free on five vertices. It cannot contain a C5, since the P3 uses three consecutive vertices of such a cycle and the remaining two would have to be adjacent, contrary to independence. Hence it is bipartite. Likewise the reduced link at y is bipartite. The edge xy has at most four pages, two of which are the triangles with wings a,b; its remaining common outside ports number at most two. Consequently *for any prescribed color h_xy* we may choose independent complement phases on the two reduced bipartite links making each triangle xyz nonmonochromatic: each common outside port forbids at most one of the four phase pairs, at most two in total. This works for arbitrary frozen outside colors.

## 3. Fix the wing phase, solve two middle interfaces
Delete all six vertices and apply minimality. Choose a common wing-arm color s for a,b; color their z spokes 1−s. Color both edges from each wing to x and y by 1−s. Set xy=s. This fixes both interior triangles involving x,y with a wing and all triangles with a wing, x or y, and an external site. Choose the exterior phases of x,y as in §2. They do not depend on the remaining middle interface.

At u its five exterior neighbors are X0, the other normal X port, Y0,Y1,z_u. The exterior link has exactly z_u joined to the three sites X_other,Y0,Y1; plus either, neither, or both edges from X0 to Y0,Y1. Let t be the color of the spoke uz_u. Set ux=1−t, ensuring its only triangle with an exterior vertex z_u is good irrespective of the color of x-z_u. At u let r be the common color of ua,ub. It suffices to choose the five exterior spoke bits with:
1. Every frozen link edge has the NAE property with the corresponding two spoke bits.
2. If t=s, require r=s (the internal face uax, and likewise ubx).
3. If r=s, require both X0 and X_other spokes to be 1−s (triangles with a wing and these shared ports).
Leave the two Y spoke bits available. Exactly the same conditions hold at v with its own middle bit q and color vy opposite the color of vz_v.

For a fixed s and arbitrary frozen middle inputs, compute its signature set (r,Y0,Y1). Pair the two sets: choose h=color(uv) such that (h,r,q) is NAE and neither common Y has both middle spokes equal h. This is the entire remaining triangle constraint.

**Finite exact lemma:** every pair of outside middle inputs admits such a choice of s, two signatures and h. There are 72 named inputs per middle (three fixed edges with arbitrary two colors, optional X0–Y edges with absent/color0/color1), and all 5,184 ordered pairs pass. This includes both two-edge middle charts and independent frozen bits.

```js
let M=[];
for(let typ=0;typ<4;typ++){
 let E=[[1,4],[2,4],[3,4]];
 if(typ&1)E.push([0,2]);if(typ&2)E.push([0,3]);
 for(let f=0;f<1<<E.length;f++){
  let F=[new Set,new Set];
  for(let s=0;s<2;s++)for(let b=0;b<32;b++){
   let t=b>>4&1;
   if(E.some(([i,j],k)=>(b>>i&1)===(b>>j&1)&&(b>>i&1)===(f>>k&1)))continue;
   for(let r=0;r<2;r++){
    if(r===1-s&&t===s)continue;
    if(r===s&&((b&1)===s||(b>>1&1)===s))continue;
    F[s].add(r+2*(b>>2&3));
   }
  }M.push(F.map(x=>[...x]))
 }}
let tests=0;
for(let A of M)for(let B of M){let ok=false;
 for(let s=0;s<2;s++)for(let U of A[s])for(let V of B[s])for(let h=0;h<2;h++){
  let r=U&1,q=V&1;if(r===q&&r===h)continue;
  if((U>>1&1)===h&&(V>>1&1)===h||(U>>2&1)===h&&(V>>2&1)===h)continue;
  ok=true;
 }if(!ok)throw Error('uncovered middle pair');tests++;
}
if(M.length!==72||tests!==5184)throw Error('census');console.log(tests)
```

The three remaining interior face types are a-u-v and b-u-v, guaranteed by (h,r,q), and a-v-y/b-v-y already guaranteed by condition 2 at v. All triangles with one removed vertex are covered by their corresponding proper reduced link or the checked frozen middle links. Triangles with two removed vertices are accounted for by wing arm colors, the ux/vy opposite z-spoke choice, the paired x/y exterior phases, or the two Y port tests. Thus every frozen coloring outside the shadow extends.

## Consequence and scope
Combining with the widened exact diamond compiler, the only failed named wing chart is universally removable by this larger six-star operation. If the four diamond vertices and their shadow sites are physical distinct vertices as specified, a minimum counterexample cannot contain that diamond. Pinches where two normalized diamonds meet at the same two tips are included in the shadow chart when the central x-y edge is also four-page: this repair never assumes its page count is three, only at most four. Other pinch configurations must be checked with the literal host labels; the proof does not assert independent deletion of abstract copies. The triangle module and the residual four-page networks still require work.
