# The ternary tournament tower can carry a Moore cycle, but cannot retain all its local rotations

At depth d, take the lexicographic power of the directed triangle on the 3^d ternary leaf addresses: compare two addresses at their first different digit, using 0→1→2→0. Write T_d for the resulting ordinary tournament. At any finite depth it is an A000568 node; the rooted-block presentation as a tree is intrinsic, not an extra labeling assumption.

For this tournament the exact answers are:

* The undirected graph of a Moore cycle on all leaves can preserve at most 3^d tournament automorphisms. An odometer cycle attains it.
* At depth d the optimum occurs in exactly 2^(d−1) inequivalent undirected cycle types, up to automorphisms of T_d.
* At 27 leaves, a most symmetric cycle keeps 27 of the 1,594,323 automorphisms, an exact index of 59,049, and there are four inequivalent optimal cycles.

This addresses the geometry of a one-parent/three-children recursion. It does not identify the underlying tree with an undirected degree-two graph.

## A tournament detects its split tree with one triangle count

An arc whose endpoints first differ at depth j (root depth 0) lies in exactly 3^(d−j−1) directed triangles. The third leaf must be in the remaining child of that same split. A leaf in an earlier exterior block sees both endpoints identically, and one in either occupied child cannot complete the triangle. Thus the split depth is an unlabeled invariant of each vertex pair. All nested prefix equivalence relations, and therefore the entire rooted tree, can be recovered from these counts.

An automorphism must act on each sibling triple by a cyclic rotation, because it preserves the three directed block arcs. Conversely any independent collection of such rotations is an automorphism. The group G_d is the iterated wreath product given by G_d=G_(d−1)^3 ⋊ C3, with one local ternary digit of group data per internal vertex. Its order is 3^((3^d−1)/2), and its simple factors are all C3; no new nonabelian simple factor appears as the recursion grows.

It is transitive on unordered pairs of each split depth. Thus an undirected graph invariant under the whole G_d must use either no pairs of a given depth or all of them. Including depth j contributes exactly 2·3^(d−j−1) neighbors per leaf, and also supplies triangles. The only degree-two invariant choice is the bottom depth, giving a disjoint union of triangles. For d>1, a connected invariant graph must use the root orbit and has degree at least 2·3^(d−1). In particular, retaining the whole recursive rotation group is incompatible with a connected degree-two walk.

## Best surviving cyclic symmetry

A degree-two connected graph on all N=3^d vertices is C_N. Its dihedral automorphism group has order 2N, so an odd-order subgroup preserving both structures has size at most N and belongs to rotations. Label the leaves by residues mod 3^d with the first digit least significant. Addition by 1 carries in the usual way and preserves the first-difference orientation (the carry into the first unequal digit is the same on both inputs). Its Hamilton orbit is a cycle attaining N common symmetries.

For any g∈G_d define a signature s(g)∈F3^d: the jth digit is the sum modulo 3 of all local rotation amounts at depth j. It is a group homomorphism because composition only permutes the vertices of each tier before adding local rotation amounts. An element is a full leaf cycle iff all signature entries are nonzero. Indeed its root must be a 3-cycle, and the three-step return on any root subtree is the ordered product h of its three sections. The full-cycle test reduces to the same test on h, whose signature consists precisely of the remaining digits of s(g).

For a fixed root 3-cycle, conjugating by independently chosen subtree coordinates can make two successive sections identities and leaves h as the third up to conjugation in G_(d−1). This is the usual cycle-product calculation, or follows by assigning subtree frames successively along the root cycle. Thus the full cycles have exactly one conjugacy class per nonzero signature vector. Reversal sends g to g^−1, which negates every signature entry. For an undirected optimal cycle its two oriented successors are exactly g and g^−1, so the 2^d classes pair to 2^(d−1). The centralizer of a full cycle in the symmetric group consists of its own powers (the image of one vertex fixes a commuting map), all lying in G_d. Thus each oriented class has |G_d|/N elements and the total number of optimal undirected cycles on the named leaves is 2^(d−1)|G_d|/N.

## Keep the three structures separate

* **Tree / tetrahedron:** if a tetrahedron is attached by one parent face, its remaining three faces can host three children. Stacking on boundary faces with fresh opposite vertices produces a tree of tetrahedra; its dual has one parent plus three children away from the root, not degree two. Each finite stacked 3-ball is contractible. This is the appropriate abstract shadow of the three-child Berggren/Farey tree, without saying the child rotations preserve Pythagorean leg values. Compare the archive's [tree-built tournaments](../../01-canon/theorems/THM-5257-tree-tournaments-built-one-node-at-a-time-transitive-iff-depth-first-the-3-cycles-are-ancestor-descendant-interloper-triples-and-the-collatz-breadth-first-counts.md), which use a different pair rule.
* **Moore clock:** the odd cycle C_N has degree two and diameter (N−1)/2, so attains the ordinary finite Moore bound. At N=27 the diameter is 13. The compatible odometers form addition by 1 on Z_3 in the inverse limit; the orbit graph is a union of bi-infinite lines, not a connected ternary tree. The Petersen graph is the cubic diameter-two example, not an infinite cubic family. [Damerell's theorem](https://doi.org/10.1017/S0305004100048015) rules out nonpolygonal finite Moore graphs of diameter at least three.
* **Torsion / ordinal target:** the [Golay tetrahedra](ramanujan_binary_golay_89_cell_associativity_six_mark_torsion_20261212.md) are four-point subgroups of a two-torsion additive group, unlike the stacked topological tetrahedra and unlike this three-power wreath group. For #592 the lesson is a limit on the analogy: complete independent sibling symmetry forces any nonempty invariant edge orbit to contain a triangle. This does not establish such symmetry for arbitrary ordinal colorings, or build a cofinal independent set for Darby's actual graph.

## Exact replay

The test counts all edge triangles and enumerates all 1,594,407 local rotations in depths 1 through 3; it independently checks the full-cycle test and the size of every signature class.

```js

function run(d){
 const N=3**d, K=(N-1)/2, n=3**K, offs=Array.from({length:d},(_,k)=>(3**k-1)/2);
 const paths=Array.from({length:N},(_,i)=>Array.from({length:d},(_,k)=>Math.floor(i/3**k)%3));
 function arc(x,y){const k=paths[x].findIndex((t,k)=>t!==paths[y][k]);return k>=0&&(paths[y][k]-paths[x][k]+3)%3===1;}
 for(let x=0;x<N;x++)for(let y=0;y<N;y++)if(arc(x,y)){
  let z0=0;for(let z=0;z<N;z++)if(arc(y,z)&&arc(z,x))z0++;
  const j=paths[x].findIndex((t,k)=>t!==paths[y][k]);
  if(z0!==3**(d-j-1))throw Error("triangle marker");
 }
 const shift=new Uint8Array(K),hist=new Map();
 for(let g=0;g<n;g++){
  for(let i=0,z=g;i<K;i++,z=(z/3)|0)shift[i]=z%3;
  const sums=offs.map((k,j)=>shift.slice(k,k+3**j).reduce((a,b)=>a+b,0)%3);
  function map(x){let y=0,v=0;for(let j=0;j<d;j++){
   const k=paths[x][j];
   y+=((k+shift[offs[j]+v])%3)*3**j;v=v*3+k;
  }return y;}
  let q=0,period=0;do{q=map(q);period++;}while(q!==0&&period<N);
  if((period===N)!==sums.every(v=>v))throw Error("cycle criterion");
  if(period===N){const key=sums.join("");hist.set(key,(hist.get(key)??0)+1);}
 }
 if(hist.size!==2**d||[...hist.values()].some(v=>v!==n/N))throw Error("orbit counts");
 return {d,N,n,cycles:[...hist.values()].reduce((a,b)=>a+b,0)};
}
for(let d=1;d<=3;d++)run(d);
```
