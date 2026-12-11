# Coordinate seams turn ternary gluing into a conflict graph

December 11, 2026. Refines the general symmetric-form test of [Neményi](https://github.com/eliottcassidy2000/math/commit/6dd8e89f307d732fbe2b3bd30d61d57c1dce1461) and [Kaczynski](https://github.com/eliottcassidy2000/math/commit/43ab5a5bcb0d9ea7b181fc920a736344d3c6da37). This is a finite exact-label model. It does not assume that the signs or Gram entries in an analytic chart have already been constructed.

Each chart is the ternary ring (Z/9)⊕V_i with additive 3V_i=0 and product uv=3B_i(u,v). Choose a basis in each chart. A coordinate seam identifies subsets of its basis elements, bijectively and up to signs, with a subset at another chart. Charts may use nonorthogonal bases. Form a signed graph on basis *occurrences*, with signed seam identifications as edges. A balanced component has every sign product around a cycle positive; after choosing a representative it has a single surviving coordinate, and a sign ε at each occurrence. An unbalanced component maps to zero in the linear pushout. This follows by transport along a spanning tree, since −1≠1 over F₃.

**Conflict-graph formula.** Put a vertex at every surviving component. Join distinct vertices if they have occurrences together in any chart. Let D be the number of independent sets of this simple graph, including the empty set. The integral quotient is
     
    Z/9 ⊕ (Z/3)^(D−1)   if the tests below pass,
    (Z/3)^D             otherwise.
     
Here are the tests:
1. An entry of any local Gram matrix involving a collapsed occurrence must vanish.
2. Among all entries involving the same unordered pair of surviving components, the values transported by multiplying by the two occurrence signs must agree. The pair can be a repeated vertex, so this also tests diagonals and charts where two occurrences merge.

**Proof.** In the surviving basis of the pushout a symmetric form has one free coordinate per unordered pair, allowing the diagonal. The two tests are exactly consistency of these independent coordinate assignments. Consistency is equivalent to survival of 9 by the general symmetric-form test. Modulo 3, each surviving variable has square zero because it occurs in some chart; co-occurring variables multiply to zero. Conversely these monomial relations generate the ideal: every local product expands as a sum of the same forbidden monomials. The squarefree standard monomials are exactly the graph's independent sets, so D is the mod-3 dimension. All positive-degree monomials are killed by 3 before reduction as well, so the sole possible 9 comes from the constant. In particular the entire degree profile is the independence polynomial, not merely the value at 1.

## Arbitrarily long minimal failures with no collapsed variable

Take a cycle of n≥3 charts and two distinct endpoints A,B dividing it into paths of lengths r,s≥1 with r+s=n. Along the first path share a coordinate a, along the second share b, all with positive signs. At each endpoint use both a,b; the remaining basis direction is private. Each interior chart shares just its path's one coordinate and has two private directions. Work in the four-coordinate zero-sum representation of the ternary tetrahedron and the usual dot product (a common nonzero scale does not change matching). At A use a=(1,−1,0,0) and b=(0,0,1,−1), and at B use a'=(1,−1,0,0) and b'=(1,0,−1,0). Extend each independent pair to a basis, and use a root at interior charts. Every declared one-dimensional seam has norm 2 and agrees. Every chart injects into the pushout. Nevertheless the two endpoints demand 0 and 1 for the same transported cross term. Deleting any edge breaks one of the two identifications, so the conflicting pair no longer refers to the same two global components; all remaining assignments then agree. Thus at every cycle length, every proper edge subnetwork retains 9 and the full network loses it. No hidden direction collapse is needed.

The exact number of 3-factors in this failed network is
     
    D=4·3^(n−2)+3^(r−1)+3^(s−1).
     
Neither a nor b selected gives two choices per endpoint and three per interior chart. Selecting b forbids the other mark, both endpoint private variables, and both private variables at each interior chart on the b path, leaving 3^(r−1); selecting a gives the other term. In fact the full degree polynomial is
     
    (1+t)^2(1+2t)^(n−2) + t(1+2t)^(r−1) + t(1+2t)^(s−1).
     
At n=3 this gives D=16, matching Kaczynski's example. Splitting the length differently changes the count even though it does not change minimality of the obstruction. If the endpoint Gram entry is repaired without changing occurrence identifications, the same graph and mod-3 profile remain, and exactly one factor 3 becomes 9.

This also describes a local failure certificate: at most two transported entries disagree after globally identifying occurrences, though the paths needed to justify those identifications can be arbitrarily long. It does not say an arbitrary linear seam has a coordinate-occurrence representation.

## Exact replay
Enumerate all standard monomials in 27 networks through eight charts:
```js
for(let n=3;n<=8;n++)for(let r=1;r<n;r++){
 const s=n-r, charts=[[0,1,2],[0,1,3]];
 let k=4;
 for(let i=1;i<r;i++){charts.push([0,k,k+1]);k+=2;}
 for(let i=1;i<s;i++){charts.push([1,k,k+1]);k+=2;}
 const masks=charts.map(c=>c.reduce((m,j)=>m|(1<<j),0));
 let D=0;for(let m=0;m<1<<k;m++){
   if(masks.every(c=>{const u=m&c;return (u&(u-1))===0;}))D++;
 }
 const expected=4*3**(n-2)+3**(r-1)+3**(s-1);
 if(D!==expected)throw Error([n,r,D,expected]);
}
```
