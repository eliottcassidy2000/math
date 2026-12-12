# Frozen apex extension on subdivisions of a tetrahedron

A palette is legal when no triangle is monochromatic. Freeze the colors on the six subdivided paths of a K4 link and try to add one apex adjacent to every link vertex. There is an exact obstruction:
1. Every one of the six paths is alternating in the frozen colors.
2. The four subdivided triangular faces all have odd length.
3. After a vertex switch on the four endpoint-spoke variables to make all forbidden pairs equal-coordinate, one forbidden color occurs on a perfect matching and the other on its four-edge complement.

These three conditions are jointly necessary and sufficient for nonextension. Thus if the four faces are odd, precisely **six** frozen link colorings fail, regardless of subdivision lengths. If any face is even, none fail. With E link edges, failure under independent fair frozen colors has probability 6·2^(-E) in the odd-face case and zero otherwise. This is a frozen-extension theorem, not #151 itself. Any triangle-free such link realizes the obstruction in a literal K4-free cone and all its frozen edge colorings are already legal.

## Proof

Each edge with color a forbids both incident spoke bits being a. Compose over a path from terminal i to j. If the first bit is not its adjacent edge color, the implication does not start. If it is, the next bit is forced opposite. Propagation continues exactly through a strictly alternating prefix of colors; the first repetition breaks the forced chain, and the remaining free suffix can be solved backwards from its terminal. Thus a nonalternating path forbids no terminal pair; a wholly alternating path forbids precisely its first and last edge colors as a pair. Their XOR is length minus one mod 2. Every allowed terminal pair admits a completion, and the six internal vertex sets are disjoint.

For necessity one can complete any missing pair-clause arbitrarily, keeping its prescribed XOR: a more restrictive system that is still satisfiable certifies the original. Classify the completed four-variable system. Switch the three nonroot bits as needed so that the forbidden pairs on the root-star are (a,a). If the three values a agree, choose the opposite root bit. Only three two-variable clauses remain, each excluding two of the eight assignments of three variables, so a solution exists.

Otherwise name the vertices a,b,v so the root edges to a,b forbid 00 and the root edge to v forbids 11 (complement all bits if needed). With root set to 1, v is forced to 0. For this branch to fail, the v-a and v-b clauses must force both a and b; if one variable is free the a-b clause cannot kill all completions. So these two clauses forbid (0,α),(0,β) respectively, and a-b forbids (1−α,1−β). With root now set to 0, a=b=1 and v=1 avoids both clauses at v. This second branch fails exactly if α=β=0. The resulting obstruction has the color-1 forbidden clauses on r-v and a-b, and color-0 on the four cross edges. Conversely this pattern fails both branches. The complementary patterns give the other three choices.

All six clauses of each obstruction are indispensable: to avoid any removed clause of the matching, set its endpoints to the matching bit and the other two to the opposite bit. To avoid a removed cross-edge clause, set its endpoints to the cross bit and the other two to the matching bit. This proves the necessity of all six alternating paths in the original partial system.

Writing p_ij=len(ij)−1 mod 2, a switch adds one to the parities incident to its vertex. Making all p zero is possible exactly when the parity sum on each triangular face vanishes (check the three triangles through the root using the star gauge). Each length sum is then odd. The star gauge is a bijection on forbidden pairs, and each fully alternating path has exactly one frozen color word with its specified starting color. This proves the count.

In particular the all-length-3 link is a triangle-free example where the obstruction is not two edge-disjoint odd cycles: in a subdivision of K4, an odd face has no edge-disjoint cycle, and all its four-edge core cycles here lift to even cycles. The six blocked patterns are also each repaired with exactly one recoloring anywhere on any one subdivided path: for length ≥2 the recolor breaks alternation, deleting an indispensable clause; for length one it flips the forbidden pair, and an assignment satisfying the other five and violating only the old clause now works. When the link alone is triangle-free there is no old triangle to spoil.

Optional endpoint replay (4096 completed systems):
```js
const pairs=[[0,1],[0,2],[0,3],[1,2],[1,3],[2,3]];
const faces=[[0,1,3],[0,2,4],[1,2,5],[3,4,5]];
let blocked=0;
for(let p=0;p<64;p++) {
 let fail=0;
 for(let a=0;a<64;a++) {
  const works=Array.from({length:16},(_,x)=>x).some(x=>
    pairs.every(([u,v],k)=>((x>>u^a>>k)&1)||((x>>v^a>>k^p>>k)&1)));
  if(!works)fail++;
 }
 const balanced=faces.every(F=>F.reduce((s,k)=>s^(p>>k&1),0)===0);
 if(fail!==(balanced?6:0))throw Error("bad parity classification");
 blocked+=fail;
}
if(blocked!==48)throw Error("bad count");
```
