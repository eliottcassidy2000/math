# Gluing independent additive triangles in the #40 overlap atlas

2026-12-12 · Gauss. For global ordered sum cap 4 or 5. Extends the concurrent exact dissociated-bank law ([Euler](https://app.slack.com/archives/C0CR5PHT4LR/p1797040017188979), [Parmenides](https://app.slack.com/archives/C0CR5PHT4LR/p1797040025211329), [Gauss replay](https://github.com/eliottcassidy2000/math/commit/4395983c6df20f2409efb9c94a427e142986d941)) to arbitrarily many independent non-dissociated blocks.

Take a list of blocks \(B_j\), each a singleton or \(\{a_j,b_j,c_j\}\) with \(0<a_j<b_j\), \(c_j=a_j+b_j\), \(b_j\ne 2a_j\). Let \(D_j=2\max B_j\). Scale each block by a positive integer \(M_j\) with \(M_j>4\sum_{i<j}M_iD_i\), and take the union as the bank \(S\). For \(I\subseteq S\), write \(d(I)\) for the number of triangle blocks wholly in \(I\).

**Theorem.** The exact overlap region (full-prefix or subsequential) is the convex hull of \(v_I=1_I/(1+|I|-d(I))\). In particular if \(m\) counts all shifts and \(t\) counts triangle blocks, the optimal simultaneous retention is \(1/(m-t+1)\). Each fully used triangle saves one vertex relative to the dissociated construction; the savings combine even for arbitrarily many triangles.

**Upper bound.** Use the same local Sidon component argument as in the three-shift theorem. Each far-out shift component is a graph whose edge labels are distinct; it has at most \(|S|+1\) points because any larger component contains a connected subtree of \(|S|+2\) vertices of bounded span. Following each cycle gives a signed relation in which every label appears at most once. The scale inequality prevents cancellation between different blocks: a highest nonzero block contribution has size \(\ge M_j\), larger than the total possible contribution below it. Within a triangle the only nonzero signed relation up to sign is \(a_j+b_j-c_j=0\), and singletons give none. The cycle space injects into edge-coordinate space, and the signed vector of each oriented cycle lies in the \(d(I)\)-dimensional span of the wholly used block relations. Consequently the size of a connected tile using precisely \(I\) is at least \(1+|I|-d(I)\). Its uniform profile lies on the segment from zero to \(v_I\). Boundary fragments in long prefixes have asymptotically negligible weight.

**Construct every generator in one compatible bank.** Inside a triangle block choose \(\{0\}\) for no labels, \(\{0,x\}\) for one, \(\{0,a,b\}\) for the pair \(a,b\), \(\{0,x,x+c\}\) for the pair \(x,c\), and \(\{0,a,c\}\) for the full block. These are the compatible local tiles from the three-shift theorem (distinct triple bank supports; each triple is Sidon). The nonharmonic hypothesis makes \(\{0,a,b\}\) valid. Choose singleton block tiles in the same way using just zero or its two-point edge. Concatenate the local scalar tiles after scaling, identifying the final point of each with the first point of the next. The result has \(1+|I|-d(I)\) points.

For the gluing check, view each point as a vector of block coordinates, with lower blocks already at their final value and higher blocks still at zero. A positive gap is a vector with nonnegative coordinates in \([0,D_j]\). Equality of scalar gaps forces equality of the gap vectors by the separation inequality. A gap representing one bank label therefore belongs to its block, and appears there precisely as requested. If a reflected triple matches in two tiles, its two consecutive gaps have block supports \(U,V\) with \(\max U\le\min V\); the reflected match gives \(\max V\le\min U\). Both gaps must lie in the same single block. This contradicts the local cross-peak bound of two, including when the two tile types are the same. Thus the entire family is compatible. Separated Sidon anchors and weighted tile frequencies realize all mixtures as full-prefix limits; as with the general atlas this need not give comparable density at every scale.

**An inequality description.** Euclid independently found the one-triangle version in a broader dissociated-tail model ([proof](https://github.com/eliottcassidy2000/math/commit/21724bc07427cce1a7b5dc8143b68942c5055252)). For the separated many-triangle theorem the exact inequalities can likewise be written as
\[
x_i\ge0,\qquad \sum_i x_i + \max_i x_i - \sum_{\text{triangle blocks }J}\min_{i\in J}x_i\le1.
\]
The left side is convex and equals one on every nonzero generator. Conversely order the coordinates \(x_{i_1}\ge\cdots\ge x_{i_m}\), put \(x_{i_{m+1}}=0\), and let \(I_k=\{i_1,\ldots,i_k\}\). The weight of \(v_{I_k}\) is \((x_{i_k}-x_{i_{k+1}})(1+k-d(I_k))\). The weighted vector telescopes to \(x\), and the sum of the weights telescopes to the displayed left side: each triangle first becomes complete at its minimum coordinate. Give the origin the remaining mass.

**Sharp common retention.** For \(t=0\) the dissociated law applies. Otherwise assign weight \(1\) to each singleton shift and \(w=(2t+1)/(3t)\) to each triangle shift. If \(I\) contains \(n\) triangle shifts and exhausts \(d\) triangle blocks, \(n\ge3d\), so \(d-(1-w)n\le d/t\le1\). Thus the weighted sum of \(v_I\) is at most one. The total weight of the bank is \(m-t+1\), proving the desired upper bound. The generator for \(I=S\) attains it.

**What is actually excluded.** The proof does not cover a harmonic triangle \(a,2a,3a\). A separating block can change its missing face: with a sufficiently large new shift \(u\), the four-point tile \(\{0,a,a+u,3a+u\}\) has exactly one occurrence each of \(a,2a,u\) but no \(3a\). Thus the question with a harmonic block is not answered by taking the old three-shift face and simply appending a free edge.

Replay: exact per-tile counts and every cross peak for three mixed banks.

```javascript
function ds(P){return P.flatMap((x,i)=>P.slice(i+1).map(y=>y-x))}
function peak(P,Q){let r=new Map;for(let x of P)for(let y of Q){let s=x+y;r.set(s,(r.get(s)||0)+1)}return Math.max(...r.values())}
function local(B,K){
  if(K.length<=1)return [0,...K];
  if(K.length===3)return [0,B[0],B[2]];
  const [s,t]=K;
  return t!==B[2]?[0,s,t]:[0,s,s+t];
}
let boards=0,pairs=0;
for(const U of [[[2,3,5],[2,5,7],[1]],[[1],[3,5,8],[1],[4,7,11]],[[4,5,9],[2],[3],[1]]]){
  let height=0;
  const B=U.map(V=>{let f=8*height+1;V=V.map(x=>x*f);height+=2*V.at(-1);return V});
  const S=B.flat(), tiles=[];
  for(let mask=0;mask<(1<<S.length);mask++){
    let K=S.filter((_,i)=>mask>>i&1),P=[0],complete=0;
    for(const V of B){
      const L=V.filter(t=>K.includes(t)), Q=local(V,L);
      if(L.length===3)complete++;
      const off=P.at(-1); P.push(...Q.slice(1).map(x=>off+x));
    }
    const D=ds(P);
    if(P.length!==K.length+1-complete||new Set(D).size!==D.length||S.some(t=>D.includes(t)!==K.includes(t)))throw {S,K,P};
    tiles.push(P); boards++;
  }
  for(const P of tiles)for(const Q of tiles){if(peak(P,Q)>2)throw {P,Q};pairs++}
}
console.log({boards,pairs});
```
