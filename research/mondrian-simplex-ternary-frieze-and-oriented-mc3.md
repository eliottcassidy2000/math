# The tournament simplex has a ternary frieze shadow, and its oriented apex is exact-one

The older [simplex dictionary](https://github.com/eliottcassidy2000/math/blob/2712a940827563dd47bc89163314ed91d571d53f/05-knowledge/results/simplex_tournament_mod18_20261205/README.md) uses the binary triangle coboundary to classify cut-switching. The [marked frieze and MC₃ dictionary](https://github.com/eliottcassidy2000/math/blob/2f1bc0082ab8429e96317d06114f954bc50d55e3/research/marked_frieze_wedge_mc3_rational_gram_and_quantifier_transfer_20261215.md) gives the unipotent addition/product charts and a weighted rank-three Max-Cut gadget forcing the Gram matrix of a regular tetrahedron. Put these together over **F₃, preserving face orientation**. This produces a sparse exact-one comparator on a marked tetrahedron, with a sharp statement of what reflection destroys. MC₃ here means the rank-three vector cut lane, not the archive's distinct functional-digraph cycle-product problem or the Mathieu moment conjecture.

## 1. Exact-one is the handedness of three frieze returns

Fix a directed base triangle 1→2→3→1 and an apex 0. Write aᵢⱼ=1 for i→j, aᵢⱼ=−1 otherwise. Set sᵢ=a₀ᵢ=2xᵢ−1 with xᵢ=1 if the apex beats base vertex i. The unipotent frieze transfer is U(a)=[[1,a],[0,1]], so the oriented return around each apex face reads
```
U(s_i) U(1) U(-s_(i+1)) = U(c_i),
c_i = 1+2(x_i-x_(i+1)) mod 3.
```
The unipotent calls do not forget the off-diagonal register. The return on the base is U(3)=I in F₃. The three apex registers sum to zero in F₃: this is the oriented four-face boundary check on a tetrahedron (with the chosen consistent cyclic indexing). In any tournament, an oriented triangle register is zero exactly for a cyclic triangle; for a transitive triangle its ±1 sign depends on the order of its vertices.

If the apex bits are constant, the returns are (1,1,1). With one 1, the returns are a cyclic rotation of (0,1,2); with two 1s they are a cyclic rotation of (2,1,0). Therefore
```
P = (c_2-c_1)(c_3-c_2)(c_1-c_3) mod 3
```
is 0 for constant input, +1 for exactly one, and −1 for exactly two. This is a straight-line frieze verification: U handles differences, the two-factor continuant product in the cited note handles multiplication. It is invariant under cyclic renaming of the base, not under reversing its orientation without retaining that mark.

**Literal MC₃ simplex read.** Take a calibrated labelled regular tetrahedron with vertices r, q₀, q₁, q₂, choosing positive orientation for (q₀−r,q₁−r,q₂−r). Compare the sign of det(q_c₁−r,q_c₂−r,q_c₃−r) against that reference. It gives the same 0,+,− test. The calibrated reference matters: the unmarked Gram matrix of these four vectors is identical for all six mixed inputs, since each uses the three q's in a different order. In particular even arbitrarily precise unmarked pairwise distances cannot separate exact-one from exact-two. The old MC₃ pair probes force the tetrahedron shape, not the assignment of the three face registers to its named corners. A common reflection of both the reference and the read is harmless; forgetting their relative labeling or orientation is not.

## 2. Exactly how many tournaments have the same marked face chart?

On the full labelled simplex read every ordered triangle by aᵢⱼ+aⱼₖ+aₖᵢ in F₃. A fixed root's triangle reads determine the others by the tetrahedron boundary. The fibers of this map are substantially smaller than binary cut-switching fibers:

* If T is not strongly connected and has k strong components, its chart has exactly k labelled tournaments (including T).
* If T is strongly connected, it has exactly two if it is a blow-up of a directed 3-cycle into three nonempty blocks, and otherwise exactly one. A blow-up allows arbitrary internal tournaments and every between-block edge follows the quotient cycle.

Proof: two edge charts have equal face reads iff their difference is a potential coboundary a'ᵢⱼ−aᵢⱼ=pⱼ−pᵢ, by routing through the fixed root. Normalize p at the root. If p differs across an edge, the edge must flip and −2aᵢⱼ=aᵢⱼ in F₃, so the *original* arc must go from a color to its successor around 0→1→2→0. If p agrees, the arc does not change. Conversely that condition on every edge gives a valid tournament with the same face chart. Using two colors means making a uniform directed cut. These cuts are precisely the k−1 cuts between consecutive strong components in their total order; each oriented cut fixes the color difference uniquely. Three colors imply strong connectivity since cross-block paths go around the directed cycle (including paths between vertices of one block).

Finally a three-coloring picks a rainbow directed triangle. Any other valid coloring of its three vertices is monochrome or rainbow: a two-color directed cut cannot make a directed cycle. If they are monochrome, no outside vertex can have another color, because its arcs to two of the original triangle vertices point different ways. If they are rainbow, the directed triangle fixes their colors up to global shift. Every outside vertex then has only one possible color: for any two proposed colors, test the arc to the vertex of the third color, whose prescribed directions would be opposite. Thus normalized there is at most one three-coloring, and hence one other chart, obtained by reversing the three between-block directions. The classification is for labelled charts, not A000568 isomorphism classes.

## 3. What this buys the Mondrian lane

The [geometric three-site copier](https://github.com/eliottcassidy2000/math/blob/bf32782d5465536e1c8311981d1add76f6c38c44/research/mondrian-three-site-geometric-equality-fanout.md) tests a directed cycle of binary forbidden transitions, selecting 000 or 111 in its menu. The comparator above instead distinguishes the six mixed inputs by *which way* their three return values run around a marked base. The [loaded equal-area exact-one gadget](https://github.com/eliottcassidy2000/math/blob/188d3591d3e6b78f4b901ce8bf80dcbedf1e9472/research/mondrian-equal-area-loaded-exact-one-stepped-gadget.md) already enforces the local arithmetic relation with actual external heights. The new transfer specifies a small falsification test for a proposed wire into it: require 100 to pass and 011 to fail despite their mirror-equivalent unmarked Gram reads. A construction that sees only the unordered traces or the unlabelled Gram frame necessarily fails this test. It does not supply a geometric wire, force a tiling menu, or settle a complexity question.

### Replay

Exact enumeration covers every labelled tournament through six vertices and all eight apex inputs. At n=4 there are 20 fibers of size 2 and six of size 4; at n=6 there are 18,240 singletons, 5,344 of size 2, 720 of size 3, 240 of size 4, and 120 of size 6.

```js
const counts={};
for(let n=2;n<=6;n++){
 const E=[];for(let i=0;i<n;i++)for(let j=i+1;j<n;j++)E.push([i,j]);
 const fibers=new Map();
 for(let mask=0;mask<1<<E.length;mask++){
  const A=Array.from({length:n},()=>Array(n).fill(0));
  E.forEach(([i,j],k)=>{A[i][j]=((mask>>k)&1)?1:-1;A[j][i]=-A[i][j]});
  let key='';for(let i=1;i<n;i++)for(let j=i+1;j<n;j++)key+=(A[0][i]+A[i][j]+A[j][0]+3)%3;
  const reach=A.map((row,i)=>row.map((a,j)=>i===j||a===1));
  for(let k=0;k<n;k++)for(let i=0;i<n;i++)for(let j=0;j<n;j++)reach[i][j]||=reach[i][k]&&reach[k][j];
  let s=0;for(let i=0;i<n;i++)if(!reach[i].slice(0,i).some((a,j)=>a&&reach[j][i]))s++;
  if(!fibers.has(key))fibers.set(key,[]); fibers.get(key).push(s);
 }
 const stat={};for(const f of fibers.values()){
   if(f.some(s=>s>1 ? f.length!==s : f.length>2)||new Set(f).size!==1)throw Error('fiber');
   stat[f.length]=(stat[f.length]||0)+1;
 } counts[n]=stat;
}
for(let mask=0;mask<8;mask++){const x=[0,1,2].map(i=>(mask>>i)&1);const c=x.map((y,i)=>(4+2*(y-x[(i+1)%3]))%3);const p=((c[1]-c[0])*(c[2]-c[1])*(c[0]-c[2])+27)%3;if(p!==[0,1,2,0][x.reduce((a,b)=>a+b)])throw Error('clause');}
console.log(counts);
```
