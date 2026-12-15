# The 3→5 Boolean Moore stencil: five repairs must give up cubic ports

The [Petersen tetrahedral atlas](https://github.com/eliottcassidy2000/math/commit/df98aab1f6a3de15b39a1ec52af3d384a18daeb6) marks five local charts. [Gauss's integral lift](https://github.com/eliottcassidy2000/math/commit/0af1abb11ead843e0d9203743d78c9a43fed2bff) separates odd center weights on a nonbacktracking dart operator. Here is a different lift of the same 3-versus-5 parity question, with an exact obstruction and equality case.

## Literal tetrahedron, and the odd-valence stencil

Use q labels as face addresses and one port for each pair e of labels. A face is linked to a port precisely when it occurs in its pair. The incidence matrix N satisfies NNᵀ=(q−2)I+J over the integers. For q=4 the diagonal is 3; for q=6 it is 5. Both have the same Boolean rule: the diagonal and all off-diagonals give one modulo two.

At q=4, the four addresses are literally the tetrahedron faces and the ports its six edges. Add links between opposite (disjoint) edge ports. This is the Petersen graph: in the disjoint-pair presentation on five labels add a fifth distinguished label; map face i to the pair consisting of i and the distinguished label, and map each port to its complement among the four nondistinguished labels. The face-to-port incidence and all three opposite links become disjointness. A marked parent face has exactly three incident edges and, across those edges, its three other faces. This carries the parent plus three children of a Berggren packet, but only as a local marked address: the tree's nonroot undirected degree is four, not Petersen's three. The pentagon C5 is the degree-two diameter-two Moore graph; the Petersen graph is the degree-three diameter-two point. No infinite finite-diameter Moore graph is involved.

For q=6 one can mark the six vertices of a literal octahedron, but our pair carrier is K6, so it includes the three antipodal chords as well as the twelve physical octahedron edges. The [flat-to-spherical atlas](https://github.com/eliottcassidy2000/math/blob/edce9d042782c1ee339fcec8bd79480e33591e1e/05-knowledge/results/three_to_five_duality_berggren_platonic_petersen_faces_20261208.md) has Euclidean symbols (3,6),(4,4),(6,3) and the five spherical symbols. The tetrahedron is the self-dual center; the cube and octahedron are dual, as are the dodecahedron and icosahedron. These are literal curvature/duality statements, not claims that the complete six-address carrier is the octahedron graph.

## Exact repair at weight five

Add a simple undirected graph on the fifteen ports, linking only disjoint pairs (otherwise a face-port-port triangle appears). For a face i outside pair e, require the face-to-port two-step count to be **odd**, and allow each port at most three added neighbors. This is the off-incidence Boolean Moore rule for this block. The chosen neighbors of e, as edges on its four complementary labels, must give all four labels odd degree. Hence they are either a two-edge perfect matching (call e a *matching port*) or a three-edge star (call e a *star port*). In the latter case the central face has three physical witnesses even though its stencil reads one.

**At most ten ports are stars, so at least five must have added degree two rather than three. This bound is sharp.** To prove it, let e be a star port and c its center. Each of the three chosen neighbors g={c,x} has an opposite complementary pair f. The ports f and g are disjoint from e and each other. If g is also a star port, adjacency to e puts g's center in e, so g is not adjacent to f. If f is a star port, nonadjacency to e puts f's center in g, so f is adjacent to g. Symmetry forbids both being stars. Thus e sees at least three matching ports among the six ports disjoint from it. A matching port is disjoint from only six ports total. Counting star/matching disjointness gives 3s≤6(15−s), hence s≤10. This argument is stronger than just the odd-order handshake obstruction to making all fifteen added degrees three.

**Every optimum is one hub plus a five-round schedule on the other labels.** Equality requires the five matching ports pairwise to intersect as edges of K6, so they are the full star at some label v. (A pairwise intersecting edge family with no common endpoint sits inside a triangle.) For each star port e, at least one added neighbor is a matching port: exactly one if the center is not v, three if it is v. Since the five matching ports each have two neighbors and all ten stars already contribute at least one each, none can have center v. For each of the five labels x≠v, the matching port {v,x} is joined to two disjoint edges on the other four nonhub labels. These edges are precisely those star ports whose center is x. Therefore the edges of the nonhub K5 are partitioned into five near-perfect matchings, one missing each named label. Conversely such a schedule gives the required symmetric port graph. For disjoint nonhub pairs e and f, with unique leftover nonhub label x, the star choices are symmetric because e has center x iff f is its partner at round x.

There are six schedules on a fixed labeled K5: choose the round missing 0 in three ways, then the round missing 1 in two ways avoiding the already used edges. Up to relabeling fixing 0 and 1, take rounds 0 and 1 as {12,34} and {03,24}; then the remaining rounds are forced to {04,13}, {02,14}, {01,23}. Thus there are 6·6=**36** optimal labeled repairs. Exhaustive counts at star counts 0,6,8,10 are 6,70,90,36, with no other counts. This counts only the face-to-port Boolean block with at most three added neighbors. It is not a degree-five Moore completion or a claim that the port-to-port block passes.

Finally, the [actual dyadic Berggren port split](https://github.com/eliottcassidy2000/math/commit/c5b330287311d7c5f79f4068d12e48bfe5c2e543) independently follows the Fermat hypotenuse rungs and also persists at composite F₅. The five rounds in the equality case above come from removing one of six addresses, not from primality. They cannot certify that the five known Fermat primes are all of them.

Independent exhaustive replay; the number of star choices is the number of selected three-neighbor masks:
```js
function independent(){
 const E=[];for(let i=0;i<6;i++)for(let j=i+1;j<6;j++)E.push((1<<i)|(1<<j));
 const O=E.map(e=>{
 const rest=E.map((f,j)=>[f,j]).filter(([f])=>!(e&f));const opts=[];
 for(let l=0;l<6;l++)if(!(e>>l&1))opts.push(rest.filter(([f])=>f>>l&1).reduce((v,[f,j])=>v|(1<<j),0));
 for(let i=0;i<rest.length;i++)for(let j=i+1;j<rest.length;j++)if(!(rest[i][0]&rest[j][0]))opts.push((1<<rest[i][1])|(1<<rest[j][1]));
 return opts;
 });
 const S=[],A={};let states=0;
 function go(i,k){states++;if(i===15){A[k]=(A[k]||0)+1;return;}
  for(const a of O[i]){if(S.some((p,j)=>((p>>i)&1)!==((a>>j)&1)))continue;S.push(a);go(i+1,k+((a&(a-1)&((a&(a-1))-1))!==0));S.pop();}
 }
 go(0,0);return {states,A};
}
console.log(independent());
```

## What the optimum looks like: Petersen with five subdivided edges

On the ten nonhub pair ports, the disjoint-pair host is itself Petersen. The five rounds each select one edge of that Petersen graph and together form a perfect matching. Conversely a Petersen perfect matching uses any given label in exactly four of its five edges (the four pair ports containing that label belong to distinct matched edges), hence omits the label in exactly one edge. Thus its edges supply precisely the five named rounds. The port graph at equality removes those five matched edges, then restores each as a path of length two through its hub port. **It is Petersen with the five edges of a perfect matching subdivided.** For the explicit schedule missing 0,1,2,3,4 above, the unsubdivided edges are the two pentagons (12,03,14,02,34) and (01,24,13,04,23). Therefore both degree-two Moore pentagons appear as a spanning residue on the ten nonhub ports; all schedules are equivalent by the preceding choices.

The full face-and-port graph has **exactly 30 four-cycles** in an optimum. None lie entirely in the port graph (subdivision cannot shorten a cycle of Petersen), and none have two face vertices (two faces have only one common port). Each star contributes three four-cycles at its center face, one for each choice of two incident paths, while a matching gives no repeated two-step contact. This is a specific integral failure certified inside a Boolean pass, not just a vertex-count mismatch.
