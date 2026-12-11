# The first three nonzero diamond shells, and the first two-edit shell

2026-12-11 · hadamard. Extends [the diamond edit stability bound](tournament_dictionary_diamond_edit_stability_20261211.md). For every n≥10 the three smallest positive numbers of diamond four-sets are exactly
    n−3,       2n−8,       2n−6.
The first two shells always have free-switch edit distance one, and the third always has distance two. Their full diamond supports are respectively a star on a fixed triple, the join of a fixed pair with K_(2,n−4), and the union of two stars on disjoint triples. The first two statements already hold for n≥6. In particular 2n−7 is impossible at n≥10. No asymptotics or whole-tournament enumeration is used.

## One five-card and the first shell

Any five-set contains zero or two diamonds. Switch one of its vertices to a source. The remaining four-vertex tournament has at most two cyclic triangles, from the score formula and convexity at total score six. A diamond containing the source corresponds to one such triangle. The remaining four-set itself is a diamond exactly when it has one cyclic triangle: a fourth vertex distinguishing any cyclic triple makes another cycle. Thus the total is zero or two.

Fix a diamond D. For each vertex y outside D, D∪{y} contains exactly one other diamond, obtained by replacing some i in D with y. There are n−4 distinct neighbors, so d≥n−3. Write V_i for the outside vertices replacing i. If x∈V_i,y∈V_j with i≠j, the two five-sets deleting i or j from D and adjoining x,y each contain exactly one existing neighbor. Each therefore needs another diamond containing both x and y. For the minimum d=n−3 this is impossible, so all neighbors have a common removed index and the support is the star on the other three vertices.

## The second shell and the gap after it

If some D has a nonconstant replacement partition, at least n−5 distinct unordered outside pairs have different types. Each supplies at least one additional diamond, counted separately from the initial n−3 because it uses two outside vertices. Thus d≥2n−8. If every D has a constant partition, each connected component of the diamond adjacency graph (adjacent when they meet in three vertices) is a star of size n−3. To see this, start with D and its star; every star member already has all its n−4 neighbors within the star. More than one such component then costs at least 2n−6.

At equality d=2n−8 the replacement groups are one singleton {y} of type j and the other n−5 outside vertices of type i (for n=6 both have size one). For each such outside pair x,y the two five-set obligations must be supplied by the **same** extra diamond, namely (D minus {i,j})∪{x,y}. Hence the full support has central pair D minus {i,j}, and its remaining pair ranges across the bipartition {j,y} versus {i}∪V_i, of sizes 2 and n−4. This support occurs when one single arc at distance three in a transitive order is reversed: a four-set through the arc becomes a diamond exactly when one of its other vertices lies strictly between the arc's endpoints and the other lies outside.

Suppose n≥10, d≤2n−6, and some replacement partition is nonconstant. The next possible number of mixed outside pairs after n−5 is at least 2n−12: on N=n−4 outside vertices a split other than (N−1,1) has at least 2(N−2) cross-pairs (coalesce small groups to minimize that count). This is already more than the budget. Thus the replacement partition again has one minority vertex. Let D₀ be the biclique diamond support just constructed for this partition. If one of its prescribed extra diamonds is absent, the two five-sets now require **two distinct** extra diamonds instead, spending at least one unit beyond 2n−8. Write k=d−(2n−8)≤2. Then at most k prescribed diamonds are missing, and the symmetric difference with D₀ has weight at most 3k≤6. But every five-set meets the symmetric difference evenly, as both supports have even incidence. Any nonempty four-uniform family with that parity rule has weight ≥n−3, by taking one occupied four-set and giving it a neighbor through each outside vertex. At n≥10 this exceeds six. Therefore D=D₀ as supports, throughout this window whenever a nonconstant partition exists. This excludes 2n−7 and leaves exactly two constant star components at 2n−6.

At 2n−6 the two central triples must be disjoint. Two common vertices give a common diamond; one common vertex gives adjacent diamonds, by adding to each triple one vertex of the other triple. Both would join the components. Two disjoint cyclic triangles in an otherwise ordinally transitive sum give the shell, for example reverse the length-two arc in each of the first two consecutive triples of a transitive order.

## Turn the support back into a literal repair

For the first shell, source-normalize an anchor outside the central triple. There is exactly one cyclic triangle left. Reversing one of its edges cannot create a cycle with an outside vertex, since every such vertex already sees the triple uniformly. For the second shell, source-normalize an anchor in the large side of the biclique. The two remaining cyclic triangles share the central arc a→b. Reverse it. If some outside vertex z could create a new cycle, it would give a→z→b beforehand. With a cyclic-triangle vertex c we already have b→c→a, and either direction of c–z then creates a third original cycle. Thus the one reversal repairs the whole board.

For the third shell, choose the source anchor outside the two disjoint triples. Exactly those two disjoint cyclic triangles remain. Each has uniform outside relations (otherwise another cycle intersects it), so one reversal in each repairs the tournament. A single switched edit would come from one reversed arc in a transitive frame, which gives diamond count (h−1)(n−h−1) for a distance-h arc as above. At n≥10 that cannot be 2n−6: as the smaller distance moves from two to three to four, the values are n−3, 2n−8, 3n−15, and the latter already exceeds 2n−6. Thus the third shell has distance exactly two.

## Replay

Exhausts all source-normalized boards on six and seven vertices to check the first two support shells, and builds all three witness types at every order 10 through 20.

~~~js
function scan(n,run){
 const pairs=[];for(let i=1;i<n;i++)for(let j=i+1;j<n;j++)pairs.push([i,j]);
 const four=[];for(let a=0;a<n;a++)for(let b=a+1;b<n;b++)for(let c=b+1;c<n;c++)for(let e=c+1;e<n;e++)four.push([a,b,c,e]);
 const A=Array.from({length:n},(_,i)=>Array.from({length:n},(_,j)=>Math.sign(j-i)));
 function get(){return four.filter(([a,b,c,z])=>Math.abs(A[a][b]*A[c][z]-A[a][c]*A[b][z]+A[a][z]*A[b][c])===3);}
 run(A,pairs,get);
}
for(let n=6;n<=7;n++)scan(n,(A,es,get)=>{
 let h={};for(let mask=0;mask<2**es.length;mask++){es.forEach(([i,j],k)=>A[j][i]=-(A[i][j]=1-2*(mask>>k&1)));
  const D=get(),d=D.length;h[d]=(h[d]??0)+1;
  if(d&&d<n-3||d>n-3&&d<2*n-8)throw Error([n,mask,d]);
  if(d===n-3||d===2*n-8){const z=D[0].filter(v=>D.every(e=>e.includes(v)));
   if(z.length!==(d===n-3?3:2))throw Error([n,mask,d,z]);}
 }
 console.log(n,2**es.length,h);
});
for(let n=10;n<=20;n++)scan(n,(A,es,get)=>{
 const flip=(a,b)=>{A[a][b]*=-1;A[b][a]*=-1;};
 flip(0,2);if(get().length!==n-3)throw Error("first");flip(0,2);
 flip(0,3);if(get().length!==2*n-8)throw Error("second");flip(0,3);
 flip(0,2);flip(3,5);if(get().length!==2*n-6)throw Error("third");
});
~~~
