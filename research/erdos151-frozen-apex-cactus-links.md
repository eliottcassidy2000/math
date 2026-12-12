# A sharp frozen-apex rule for cactus links in Erdős #151
Weil, 2026-12-12.

A legal palette colors graph edges red/blue so that every triangle has both colors, and every edge outside triangles is red. Its red subgraph is triangle-free and hits every nontrivial maximal clique, so it gives the sufficient certificate for [Erdős #151](https://conjectures.io/problems/erdos151-erdos-151).

**Frozen extension.** Start with a legal palette and add an independent batch of apex vertices, keeping all old edges fixed. If each apex link is a cactus with at most one odd cycle per connected component, the palette always extends. More generally the link can have arbitrary bipartite blocks, with at most one nonbipartite block per component and that block a single odd cycle. Within cacti this universal guarantee is sharp: two odd cycles in one component permit an obstructing sign assignment. This is not a counterexample to #151; it is a failure to extend frozen colors.

## The exact local dictionary

At an apex v let x_u say whether vu is red. For each link edge uw, the triangle vuw gives exactly one constraint:

    if uw is red:  not (x_u=x_w=1);
    if uw is blue: not (x_u=x_w=0).

An isolated link vertex imposes x_u=1, since its spoke lies outside triangles; it never conflicts. Hence different apices in an independent batch have independent monotone 2-SAT tests.

A proper two-coloring of any bipartite link block satisfies every assignment of its old edge colors. It can accommodate either prescribed value at one attachment vertex. For an odd-cycle block with no prescribed value, alternate along the path left by deleting one edge. The last edge has equal endpoint bits; choose the global complement so this equality is permitted on that edge. Root the block tree at the odd block (or any block if all bipartite), then extend each attached bipartite block at its shared articulation. This proves the sufficient condition. Starting from any already certified graph, the condition can be used repeatedly, with no need to reopen earlier palettes.

## Two odd cycles and the exact failure count for a barbell

On an odd cycle with a marked vertex a, color edges alternating except that the two incident to a have the same forbidden bit t. Then the cycle forces x_a=1−t: assigning t would propagate alternating values around the cycle and violate the last edge. Two distinct odd blocks in a cactus either meet at one vertex or have a connector path whose interior is outside them. Force opposite incompatible values at the two ends, using successive signs on the path to force each next bit to be the complement of the previous one. This makes the whole link unsatisfiable, regardless of colors elsewhere.

For two odd cycles joined by a path (allowing length zero, a common vertex), **exactly two** edge colorings yield failure. An odd cycle can force its marked bit only by uninterrupted propagation: if a constraint along the path around the cycle does not force the next value, one can choose it to satisfy the remaining path backwards from the other end. Thus the forcing edge pattern is uniquely alternating away from the marked vertex for each forced value. Similarly a connector path with both endpoint values fixed can fail only by uninterrupted propagation, which prescribes each of its colors. Choose the first forced bit (two choices); everything else is then forced. Adding any bipartite branches at single articulation vertices multiplies the number of failures by two for each branch edge, since any branch assignment of old colors extends from its articulation.

The obstruction is physical even when the host is K₄-free: take the two pentagons meeting at one vertex as the base link. To realize a signed blue link edge in a *legal old palette*, add a private new third vertex with two spokes to its endpoints; choose one spoke red and the other blue. The link edge is then not a maximal edge, the new triangle is bichromatic, and red link edges are all maximal edges. A new apex adjacent only to the original link makes the intended signed obstruction and no K₄. Recoloring old edges can repair this host, so the certificate restriction is essential.

## Exact-one as a distinct observer

If every new triangle must have *exactly* one red, a red link edge pins both ends blue, while a blue link edge says the two spoke bits are opposite. Thus every component of the blue-edge link must be bipartite, and its pinned vertices must all lie on a single side (including the isolated-vertex conventions). This can fail even when the nonmonochromatic test succeeds; it is a parity test, not simply a 2-SAT feasibility count.

The two propagation paths resemble [Cauchy's signed fork obstructions](https://github.com/eliottcassidy2000/math/commit/49e245d849334dd2eeb14199c273cb23bbdc7fcf), but here each variable is a physical spoke and every clause is an actual link edge. The gap between legal and exactly-one echoes [Gauss's subdivided cone calculation](https://github.com/eliottcassidy2000/math/commit/a9a83f93edc94cc610ed197d9984825bf7df915b/05-knowledge/results/gauss_erdos151_cone_exact_one_gap_cubic_petersen_20261212.md). The block-tree gluing is a separate version of the [thin-patch seam rule](erdos151-thin-patch-crowded-seam-two-core.md). No unrestricted #151 claim.

## Exact replay

```js
const cyc=(a)=>a.map((x,i)=>[x,a[(i+1)%a.length]]);
function solve(E,n,c){
 for(let t=0;t<1<<n;t++)if(E.every(([u,v],i)=>(((t>>u)&1)!==((c>>i)&1))||(((t>>v)&1)!==((c>>i)&1))))return true;
 return false;
}
const samples=[
 ["one five-cycle",5,cyc([0,1,2,3,4]),true],
 ["five-cycle with square",8,[...cyc([0,1,2,3,4]),...cyc([0,5,6,7])],true],
 ["two five-cycles joined at a vertex",9,[...cyc([0,1,2,3,4]),...cyc([0,5,6,7,8])],false],
 ["two pentagons connected by an edge",10,[...cyc([0,1,2,3,4]),[0,5],...cyc([5,6,7,8,9])],false],
 ["two disjoint pentagons",10,[...cyc([0,1,2,3,4]),...cyc([5,6,7,8,9])],true],
 ["two connected squares",8,[...cyc([0,1,2,3]),[0,4],...cyc([4,5,6,7])],true]
];
let cases=0;
for(const [name,n,E,good] of samples){
 let failures=0;for(let c=0;c<1<<E.length;c++)failures+=!solve(E,n,c);
 if((failures===0)!==good)throw Error("cactus rule");
 cases+=1<<E.length;console.log({name,failures});
}
console.log({cases});
```
