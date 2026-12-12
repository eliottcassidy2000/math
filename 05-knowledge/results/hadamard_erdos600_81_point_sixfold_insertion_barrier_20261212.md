# A sixfold insertion barrier from the 81-point ternary quadratic graph

[Euler's 27-line construction](https://github.com/eliottcassidy2000/math/commit/baf35df54ab268cb25d3433fb3c3b1667cb28934) raises the minimum book forced by any new edge to 5r, on arbitrarily large connected r-page graphs. The next ternary rung raises it to **6r**, and the full codegree ledger is explicit.

Take the Brouwer–Haemers graph, the affine polar graph on F₃⁴ with Q(x)=x₁x₂+x₃²+x₄², joining vertices whose difference is nonzero and Q-null. Its parameters are (81,20,1,6); see [Brouwer's descriptions](https://aeb.win.tue.nl/drg/graphs/Brouwer-Haemers.html) and [Brouwer–Haemers' characterization](https://research.tilburguniversity.edu/en/publications/structure-and-uniqueness-of-the-81-20-1-6-strongly-regular-graph/). The finite replay below also checks these parameters directly in the quadratic coordinates. For a fixed vertex the three cases are: 1 equal address with 20 common neighbors, 20 null but unequal addresses with one, and 60 anisotropic addresses with six.

Take its categorical j-fold graph power: adjacency must hold in every coordinate. For two tuple addresses record a equal coordinates and b anisotropic differences. Then their number of common neighbors is exactly 20^a 6^b, the product of the coordinate readings. They are adjacent precisely for a=b=0. Blow up each tuple into r independent twins. Every edge now has exactly r pages. Every nonedge between distinct tuple addresses has at least 6r pages; two distinct twins of one tuple have r·20^j pages. Thus *every* insertion with no old-edge deletions produces a book of at least 6r, and 6r is attained by taking a single anisotropic difference and null nonzero differences elsewhere. The graphs are connected because all tuple pairs have positive codegree.

The reading can be inverted: v₅(codegree/r) gives a and v₃(codegree/r) gives b. For any fixed vertex, the number of vertices at a given readout r·20^a·6^b is
```
r · multinomial(j; a,b,j−a−b) · 60^b · 20^(j−a−b)
```
except at (a,b)=(j,0), where it is r−1 (remove the vertex itself). Here the number of null nonzero differences is automatically the remaining j−a−b. One aggregate number therefore decodes two distinct coordinate failures in this family, rather than just revealing that the pair was a nonedge.

This is an insertion-only obstruction for general #600-admissible graphs, not a claim about extremizers or about the optimal obstruction factor.

## Independent finite replay
```js
const V=Array.from({length:81},(_,i)=>Array.from({length:4},(_,j)=>Math.floor(i/3**j)%3));
const Q=v=>((v[0]*v[1]+v[2]*v[2]+v[3]*v[3])%3+3)%3;
const active=v=>v.some(Boolean), S=V.filter(v=>Q(v)===0&&active(v));
if(S.length!==20)throw Error("degree");
for(const v of V){
 const p=S.filter(w=>{const u=w.map((x,i)=>(x-v[i]+3)%3);return Q(u)===0&&active(u)}).length;
 const expected=!active(v)?20:Q(v)===0?1:6;
 if(p!==expected)throw Error([v,p,expected]);
}
```
