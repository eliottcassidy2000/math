# Alexander’s horned sphere and the spatial linking spectrum of a tournament

**Two separate topology tests.** The archive’s [pair-site and strong-component dictionary](https://github.com/eliottcassidy2000/math/blob/211c26fe3126bd697991ccce8e493ba123d4ca80/01-canon/theorems/THM-4892-tournament-sites-plus-construction.md) treats cyclic triangles as the first obstruction to gluing local orders. The recent [cyclic-face homology formula](https://github.com/eliottcassidy2000/math/blob/7b4dd7c3a4aae767c3bbfc57050592b193beadd1/05-knowledge/results/ramanujan_surface_cyclic_pages_minimum_tjoin_20261213.md) assigns a precise transitive-face budget to an abstract triangulated surface. Neither fixes how that surface is embedded in space. We prove a finite-mark obstruction to detecting wildness, then give an exact positive result when the ambient link information is retained instead.

## A fixed tournament skeleton on both a tame and a wild sphere

For any finite triangulation K of S², the **same named, oriented embedded one-skeleton** extends to two embeddings of K in S³: one with both complementary regions simply connected, and one with a complementary region that is not. The maps can agree even on a closed neighborhood of that one-skeleton in the surface.

Choose an open disk inside an abstract face disjoint from the one-skeleton. Its complement, after choosing a smaller closed disk in it, is a closed disk containing the one-skeleton in its interior. On the standard Alexander horned sphere choose a closed flat disk away from the horn limit, and choose an ordinary tame sphere agreeing with it on a slightly larger flat patch. The existence of an unchanged patch is explicit in [Alexander’s original construction, pp. 8–10](https://web.math.ku.dk/~moller/f03/algtop/notes/alexander.pdf#page=2): successive pairs of interlocking C-shaped tubes are added at shrinking end cells, leaving old patches away from those attachments. Map the marked abstract disk to the common physical disk. The complementary disk in each **intrinsic** sphere extends its boundary parametrization, for example by the disk extension of a boundary homeomorphism. This gives two parametrized spheres with precisely the same visible marked data. Alexander’s exterior has a noncontractible loop near a horn end; the tame sphere’s exteriors are balls.

This preserves every orientation-derived spectrum on the marked data, including score, directed triangles, strong components, and Hamilton counts for a complete tournament specified abstractly on the vertices. Only the chosen planar one-skeleton is required to lie in the sphere: a full K₆ cannot lie there; any remaining tournament arcs are abstract labels in this part. The construction also works for any specified finite refinement by putting that entire refined one-skeleton inside the common disk. It is not a statement about fixing a single dense marked set.

There is a stronger limit than missing the right finite graph. [Alexander duality, Hatcher Corollary 3.45](https://pi.math.cornell.edu/~hatcher/AT/AT.pdf#page=264) gives H₁=0 on both sides of either embedded sphere. The horned exterior has nontrivial **perfect** fundamental group: its abelianization is H₁. Every homomorphism from it to a solvable group is trivial, since a solvable group has no nontrivial perfect subgroup. In particular even all finite abelian switching voltages and nilpotent group labels on exterior loops cannot distinguish it this way. A useful added read is the actual exterior fundamental group, or the marked homotopy class of Alexander’s end loop against successively smaller neighborhoods. This is different from the intrinsic branched double of a marked face dual.

## Exact integer linking allocation for a spatial six-vertex tournament

Now embed the entire underlying K₆ tamely in S³, **not** on either sphere. Keep a fixed named tournament orientation, and separately choose a consistent convention for the signs of all triangle linking numbers: the cyclic traversal through the triangle’s vertices in increasing label order. There are ten coordinates, one for each unordered pair of complementary triangles. The set of possible vectors of **integer** linking numbers, for any fixed tournament, is exactly
```
{ z ∈ Z^10 : sum(z) is odd }.
```
For a directed triangle one may instead orient the link component in the directed sense; that only negates some named coordinates and leaves the description intact.

**Proof.** [Conway–Gordon, Theorem 1 and Fig. 1](https://people.reed.edu/~ormsbyk/138/ConwayGordon.pdf#page=3) proves the odd-total necessity and gives an embedding with one link of linking number ±1. Its proof explains why a crossing change between two disjoint graph edges changes exactly two coordinates. One can realize either sign of this elementary change for any specified disjoint edge pair: take short subarcs, bring them together along a path avoiding the rest of the graph, introduce a cancelling pair of crossings by isotopy, and change one crossing. The local signed change is determined up to a common sign by the triangle traversals on those two edges. These moves can be repeated independently.

For any distinct triangle partitions, align their two shores so the respective overlaps have size two. The edges on those two overlap pairs give a crossing change affecting exactly the two chosen partitions. This gives a two-coordinate generator (each nonzero entry ±1) for every pair of coordinate positions. To see that their lattice has full rank, use the three partitions
```
A = 012 | 345     B = 013 | 245     C = 024 | 135.
```
With ascending cyclic traversals, the edge pairs (01,45), (13,24), (02,35) give, up to common signs, e_A+e_B, e_B+e_C, e_A+e_C. Taking their signed sum gives 2e_A. The move from A to any other position is ±e_A±e_i, which with 2e_A lets us generate e_i−e_A. These vectors and 2e_A generate every even-total vector. Starting at Conway–Gordon’s odd-total embedding gives every vector of odd total, exactly. This is an integer statement, stronger than the mod-two necessity.

**Where a transitive/intransitive read helps.** Mark each complementary pair TT, TC, or CC according as zero, one, or two faces are directed cycles. At a *fixed* orientation, the three category totals may be assigned any integers of odd sum, with a forced zero in each empty category: put the desired integer in one available coordinate of each category. There is always a TT coordinate. Indeed the number of cyclic triples is 20−Σ_v binom(outdeg v,2)≤8 by balancing the six degrees with sum 15, and every pair with at least one cyclic member uses a cyclic triple. The labeled replay strengthens the minimum number of TT pairs to three. Thus even a highly intransitive orientation can put **all nonzero triangle linking numbers on transitive triples**. No claim that zero linking number excludes every nontrivial link is made. For an embedding with no other nontrivial complementary triangle link, relabel Conway–Gordon’s one-link picture to put that link at a TT coordinate.

This separates three retained layers: intrinsic tournament allocation (what can be cyclic), ambient linking (an independent signed ledger once the spatial graph is specified), and wild complement topology (invisible to all those finite marks when localized away from them). A concrete next test is to find the analogous signed move lattice of K₇ alongside its Hamiltonian knot obstruction, rather than inferring wildness from either spectrum.

## Exact replay

Checks the support and signs of all 45 disjoint-edge moves, gives the exhibited three-coordinate signed cycle, and enumerates all 32,768 labeled six-vertex orientations for the TT/TC/CC profiles. No geometric theorem is inferred from enumeration.

```js
const V=Array.from({length:6},(_,i)=>i),tri=[],part=[];
for(let i=0;i<6;i++)for(let j=i+1;j<6;j++)for(let k=j+1;k<6;k++){tri.push([i,j,k]);if(i===0)part.push([[i,j,k],V.filter(v=>v!==i&&v!==j&&v!==k)]);}
const E=[];for(let a=0;a<6;a++)for(let b=a+1;b<6;b++)E.push([a,b]);
function orient(T,[a,b]){if(!T.includes(a)||!T.includes(b))return 0;return T.indexOf(b)-T.indexOf(a)===1?1:-1;}
let moves=[];
for(let i=0;i<E.length;i++)for(let j=i+1;j<E.length;j++){
 const a=E[i],b=E[j];if(a.some(v=>b.includes(v)))continue;
 const x=[];
 part.forEach(([u,v],k)=>{const c=orient(u,a)*orient(v,b)+orient(v,a)*orient(u,b);if(c)x.push([k,c]);});
 if(x.length!==2)throw Error("crossing support");moves.push({a,b,x});
}
const G=Array.from({length:10},()=>Array(10).fill(null));
for(const m of moves){const [[i,a],[j,b]]=m.x;if(G[i][j])throw Error("repeat");G[i][j]=G[j][i]={ratio:a*b,m};}
let ex;
outer:for(let i=0;i<10;i++)for(let j=i+1;j<10;j++)for(let k=j+1;k<10;k++)if(G[i][j].ratio*G[j][k].ratio*G[k][i].ratio===1){ex={parts:[part[i],part[j],part[k]],edges:[G[i][j],G[j][k],G[k][i]]};break outer;}
const id=new Map(E.map(([i,j],k)=>[10*i+j,k]));
function cy(T,w){const [a,b,c]=T;const u=(w>>id.get(10*a+b))&1,v=(w>>id.get(10*b+c))&1,z=(w>>id.get(10*a+c))&1;return u===v&&z!==u;}
let hist={},summary={};
for(let w=0;w<1<<15;w++){let R=[0,0,0];for(const [a,b] of part) R[+cy(a,w)+(+cy(b,w))]++;
 const k=R.join(",");hist[k]=(hist[k]??0)+1;const c=R[1]+2*R[2];(summary[c]??=new Set()).add(R[2]);}
if(moves.length!==45||!ex||Math.min(...Object.keys(hist).map(k=>Number(k.split(",")[0])))!==3)throw Error("spectrum");
console.log({ex,hist,summary:Object.fromEntries(Object.entries(summary).map(([k,v])=>[k,[...v].sort()]))});
```
