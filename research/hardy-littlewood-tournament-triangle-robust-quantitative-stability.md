# Fault-tolerant twin-window tournaments can always retain a detecting triangle

[Hadamard’s rook-grid distance](https://github.com/eliottcassidy2000/math/blob/bfda31e1988ab110ffb7df8a6270ff8c36150ab0/research/hardy-littlewood-tournament-window-fault-distance-rook-grid.md) gives optimal whole-channel fault distance n−1 for suitable complete window tournaments. A stronger construction for **n≥5** avoids all conditioning on nearly balanced long cycles: after any n−2 erasures there is still a detecting triangle. Consequently stability uses only the minimum spacing and total span of the marked log sites, not a Diophantine separation for longer cycle gains.

Color a pair right or left according to the orientation of its directed taper relative to the increasing order of its two log marks. By the [gain formula](https://github.com/eliottcassidy2000/math/blob/82a969567b4d71ef71f0c100e11e45d4ca60bf07/research/hardy-littlewood-directed-window-holonomy-tournament.md), a triangle is detecting exactly when its three signs are not all the same. For n≥6 color the two classes as evenly as possible, in *any* arrangement. For n=5 one example has right pairs 02,03,12,13 and all six others left. In contrast, n=4 can never guarantee any triangle after two erasures: remove opposite edges of K4. Its full distance-three design really can need the remaining square.

## A dense graph with only monochromatic triangles is nearly monochromatic

Let G be obtained from K_n, n≥5, by deleting at most n−2 edges. Suppose every surviving triangle is monochromatic. Then all but at most two surviving edges have one common color.

If v is universal, the triangles through v identify the colors of vx and vy whenever xy survives. The remaining graph is connected unless the missing budget n−2 is exhausted isolating one vertex there; in that exceptional case only its edge to v can have a different color.

Otherwise some v misses just one vertex w, since the average missing degree is less than two. Put S=V\{v,w}. If G[S] is connected, all its edges and the edges from v to S have a common color A. Any edge wz whose z has a neighbor in G[N(w)] belongs to a triangle containing an S-edge and is therefore A. If some z is isolated in G[N(w)], with k=|N(w)|, the missing vw, the n−2−k nonneighbors of w in S, and the k−1 missing edges of z inside N(w) consume the whole n−2 budget. The other neighbors thus form a clique; at most two w-edges can be outside A (the case k=2 accounts for both).

If G[S] is disconnected, disconnecting it costs at least |S|−1=n−3 missing edges. Equality forces a singleton component, and together with vw exhausts the budget. The clique on the remaining S vertices, joined to both v and w, has only one color by triangles; the two edges at the singleton can be exceptional. This proves the claim.

A balanced coloring of K_n for n≥6 has at least n+1 edges of each color. Removing n−2 leaves at least three of each, contradicting the dense-graph claim if all surviving triangles were monochromatic. For the n=5 example, here is a small complete replay:
```js
const E=[];for(let i=0;i<5;i++)for(let j=i+1;j<5;j++)E.push([i,j]);
const R=E.reduce((a,[i,j],k)=>i<2&&(j===2||j===3)?a|(1<<k):a,0);
const T=[];for(let i=0;i<5;i++)for(let j=i+1;j<5;j++)for(let k=j+1;k<5;k++){
 const W=E.reduce((a,[x,y],h)=>[i,j,k].includes(x)&&[i,j,k].includes(y)?a|(1<<h):a,0);
 if((W&R)!==0&&(W&R)!==W)T.push(W);
}
for(let A=0;A<1024;A++)if(A.toString(2).split('1').length-1<=3&&T.every(B=>A&B))throw Error('triangle hit');
```

## Quantitative consequence for the count windows

Let the marks have total span B and minimum distinct spacing g>0. The absolute log gain of a mixed triangle is at least 2g (the displayed signed log-length formula gives twice one of the three side lengths). Traverse its cycle in the direction with gain ≤e^(−2g), so solving costs at most (1−e^(−2g))^(−1) times coefficients bounded in terms of B. Every vertex reaches the triangle by a path of length at most two: a missing edge whose endpoints have no common neighbor would require at least 1+(n−2)=n−1 deletions. Along that short path the gain factors and their inverses stay bounded in terms of B. Thus a linear combination of the surviving window residuals recovers the named endpoint with total coefficient O_B((1−e^(−2g))^(-1)).

Under the same zero-model test as Hadamard, with t wrong and e erased whole channels and 2t+e<n−1, this yields
```
|f(t_0+x_v)| ≪_B sqrt(ε/(1−e^(−2g)))
```
whenever the surviving honest windows satisfy the specified nearby ε bound and the expression is small. The square root follows by the same one-sided averaging and monotone-count comparison; the gain denominator now cannot vanish merely from near resonance of several nonadjacent marks. This is a conditioning result for a robust equivalent test, not an arithmetic estimate for the windows.

Archive parallels: [K44 square seams](https://github.com/eliottcassidy2000/math/blob/c0fb9b6ab1a9b2ee5537f3df58a34900c179d8f8/research/k44-rectangle-perimeter-lattice-seam-and-fault-distance.md) explain why the tetrahedral exception retains a genuine square; [the Petersen closing-bank rigidity](https://github.com/eliottcassidy2000/math/blob/c38a258a31dcd0e19b212d7064186b6e5f932eea/research/petersen-optimal-closed-bank-rigidity-and-stable-multiplicities.md) distinguishes optimal fault count from stability of individual tests; [the two directed tapers](https://github.com/eliottcassidy2000/math/blob/c20843dd8383137aac3d04852fab5b181c1d8f1a/research/hardy-littlewood-two-directed-tapers-local-square-root.md) supply the local count inversion. Full twin Hardy–Littlewood remains open.
