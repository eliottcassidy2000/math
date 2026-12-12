# The projective 55|34 split in the binary Golay centroid, and a three-seam torsion test

Hardy, 2026-12-12. Builds on [Heraclitus's affine Golay/Collatz replay](heraclitus_golay23_centroid_89_and_collatz_ghost_primes_20261212.md) and [Cauchy's Folkman bridge for #592](cauchy_erdos592_boolean_tensor_barrier_and_folkman_bridge_20261212.md).

## 1. The 55|34 split is exact with the puncture marked

For a nonzero binary Golay syndrome, fix the puncture ∞ and decode the error support A of size 1, 2 or 3 in F_23. The centroid (sum A)/|A| is translation-equivariant. At each of the 23 centroids, the 89 errors split as follows:

| Type | Count |
|---|---:|
| transitive Paley triples | 55 |
| cyclic Paley triples | 22 |
| pairs | 11 |
| singletons | 1 |

A transitive Paley triple has a unique source, and each of the 23 vertices has 11 outneighbors. Thus transitive triples number 23·binom(11,2), giving 55 per centroid. The other part has 22+11+1=34. This realizes the numerical 55|34 by a tournament rule, not by identifying it with a previous Fibonacci/wing partition.

## 2. Moving the puncture: a PSL(2,23)-equivariant lift with sharp loss

Let V be the even subspace of F_2^24 modulo the extended Golay code. In the cyclic presentation of Heraclitus's replay, label finite positions by the powers Z[x]=ζ^x, and ∞ by zero. A syndrome of an even subset B is the XOR of its labels. To represent a syndrome, decode at ∞ and add ∞ exactly when the support size is odd. This gives representatives of weight zero, two, or four. The replay checks that translation and x↦−1/x both induce invertible linear maps on V by testing against the images of the eleven unit syndromes for every input. These projective transformations generate PSL(2,23). The code's classical projective symmetry is also recorded in the [Atlas](https://gaetan.chenevier.perso.math.cnrs.fr/ALG1/ATLAS.pdf#page=129).

For a puncture p choose any h in PSL(2,23) with h(p)=∞. Decode h·s at ∞, take its centroid, and apply h⁻¹ to the result. Write c_s(p) for this point. Two chart choices differ by translation and square dilation at ∞, so c is well-defined and c_{g·s}(gp)=g c_s(p). The chart shapes' Paley orientations are also well-defined. We check all 49,128 nonzero syndrome/puncture entries for each generator.

| Syndrome rep at ∞ | PSL orbit size | Distinct images of c_s | Cycles of c_s | At fixed puncture and centroid: local contribution |
|---|---:|---:|---|---|
| {0} | 276 | 24 | twelve 2-cycles | 1 singleton + 11 pairs |
| {0,1,2} | 253 | 24 | twelve 2-cycles | 11 transitive |
| {0,1,3} | 506 | 12 | six 2-cycles | 22 transitive |
| {9,12,21} | 759 | 16 | four 4-cycles | 22 transitive + 11 cyclic |
| {15,17,20} | 253 | 24 | twelve 2-cycles | 11 cyclic |

Rows classify the finite functional-graph statistics listed, not linear equivalence of the functional graphs. The two rows of size 253 have opposite local Paley types. In the size-759 orbit, each syndrome is transitive at 16 punctures and cyclic at 8. Accordingly the marked split does **not** descend to a function of syndrome alone: even the best such function misclassifies 759·8/(2047·24)=11/89 of all equally weighted syndrome/puncture pairs. Equivariance and the ordered-pair transitivity of PSL already turn the fixed-cell counts into the 16:8 puncture counts by double counting; the replay checks them directly too.

A genuine simple group acts on the *system of local tournaments*, not on any single tournament. Indeed an involution of a finite tournament would transpose some pair and reverse its arc. So its group has odd order, and by the odd-order theorem its only possible simple composition factors are cyclic of odd prime order. This does not contradict PSL(2,23) acting by moving the puncture. A small recursive comparison is the lexicographic power of the cyclic three-vertex tournament: its automorphism group on 3^d leaves satisfies G_d=G_{d−1}³ ⋊ C_3, from the canonical top three blocks, and has order 3^((3^d−1)/2). Every proper module meeting two top blocks must meet all three (the third block distinguishes the first two), and then cannot omit any vertex (such a vertex sees the other two blocks differently), proving the blocks are the maximal proper modules. This separates recursive odd local symmetry from even projective chart changes.

## 3. Three boundary circles, torsion, and a concrete #592 test

Model seams as circles, with one pair of pants for each triple of seams and annuli specifying boundary-to-seam maps of degree ±1. In homology the seam quotient has one row per pants piece, ±x±y±z=0, with repeated seams allowed. The remaining summand of H_1 is free on cycles of the incidence graph: this follows from the Mayer–Vietoris sequence for the graph of spaces, since a pants surface is generated in H_1 by its three boundaries with just the one sum relation.

* If the bipartite incidence graph (pants nodes versus seam nodes, with one edge per boundary) is a forest, there is no torsion. For any finite set of rows retain all incident seam nodes. There is a seam leaf because each pants node has degree 3. A ±1 pivot splits off one unit and removes that pants row and its leaf seam; the remaining pants still have degree 3. Thus every finite set of rows spans a primitive sublattice. Every integer relation has finite support, so the arbitrary forest case follows too.
* If all three boundaries of one piece map to the same seam in the same sign, the row is 3x=0. Here H_1=Z²⊕Z/3. This is torsion in the abelianization; the space's fundamental group itself is torsion-free, by the action of the graph-of-groups fundamental group on its Bass–Serre tree (finite-order elements fix a vertex, and all vertex groups are free).
* The parent-plus-three-children tree of primitive Pythagorean triples has degree four at internal nonroot vertices when directions are dropped. The degree-two Moore picture is instead the odd cycles C_{2d+1}, diameter d. The cubic diameter-two Moore count 1+3+6=10 is realized by the Petersen graph, of girth five. The two graphs encode different kinds of branching, rather than the ternary tree literally being a degree-two Moore graph.

For [Erdős #592](https://www.erdosproblems.com/592), consider the K4-free graph from [Schipperus, Theorem 32](https://doi.org/10.1016/j.apal.2009.12.007) on α=ω^(ω³), with no independent set of type α. Cauchy's sufficient negative route is a finite edge coloring with no monochromatic triangle; a positive arrow would let one thin to full-type independent sets in each color successively. Here is one narrower, checkable certificate: orient the actual graph's edges so its triangles are all cyclic and let B be the signed triangle-to-edge boundary matrix with columns following their directed cycles. If Bᵀu=1 can be solved over F_3, color the edges by u. Every monochromatic cyclic triangle would sum to zero in F_3, contradicting its assigned sum 1. For finite graphs this particular linear equation is solvable iff every mod-three column dependence has sum of coefficients zero. For infinite graphs the same finitely supported test is enough by compactness. A failed cyclic orientation or failed linear consistency only rules out this certificate, not other finite colorings. In fact cyclic orientability alone already suffices for a two-coloring by taking any total order of the vertices and coloring forward and backward arcs differently: each cyclic triangle then sees both colors. The linear certificate additionally solves the prescribed constant-circulation problem, but is not needed to deduce the coloring in this special case. Thus the useful first check is the actual incidence parity test for orientability, not a Smith computation on arbitrary finite miniatures. No result here establishes that Schipperus's graph passes it or resolves #592.

The orientability check is exactly bipartiteness of a half-edge graph. Its vertices are incidences (v,e) of a vertex and an incident edge. Join the two halves of each edge; also join (v,e) to (v,f) whenever e and f form the corner at v of a triangle. An orientation making every triangle cyclic induces the two colors in/out. Conversely, any bipartition tells us the in/out side at every corner; each triangle has one incoming and one outgoing arc at each of its vertices, so it is cyclic. Thus a finite odd cycle in this auxiliary graph is an exact obstruction to this orientation method, even when the original graph is infinite. A five-wheel (a 5-cycle and a universal hub) already gives such an obstruction in a K4-free graph: the five half-edges at the hub form an odd cycle. This does not rule out all finite edge colorings of that wheel or of any graph containing it.

## 4. Separate archives for the repeated numbers

* The exact [seven-vertex Hamilton-path spectrum](n7_deep_spectrum_89.out) over 2^21 labeled tournaments gives counts H=89,101,103,107,109 of 70,560; 50,400; 50,400; 0; 70,560. These are counts of tournaments with H directed Hamilton paths, not Golay fiber counts. Mod 100, 89≡−11 and 109≡9; equal frequencies do not show a mod-100 transport.
* The prime quadruplet splits by the Paley construction: 103 and 107 are 3 mod 4 and give tournaments, whereas 101 and 109 are 1 mod 4 and give undirected Paley graphs (because reversing a difference multiplies by −1). This is a structural split, not an explanation for the missing H=107.
* In the guarded Collatz calculation, the all-even 5-return E^5(x)=x/32 is the identity at modulus 31. At 31^k it fixes exactly the multiples of 31^(k−1), so the unit alias disappears already at 31². More precisely the order of 2 mod 31^k is 5·31^(k−1), by v_31(2^5−1)=1 and the binomial lift. This is a modular ghost, not a new rational track synchronization.

## Replay (Node.js)

```js

const q=23,I=q,R=[...Array(24).keys()],m=x=>(x%q+q)%q,iv=x=>{for(let y=1;y<q;y++)if(m(x*y)==1)return y;throw Error("inverse");};
const ok=(b,s)=>{if(!b)throw Error(s)};
const Q=new Set(R.slice(1,q).map(x=>m(x*x)));
const poly=(1<<11)|(1<<9)|(1<<7)|(1<<6)|(1<<5)|(1<<1)|1;
let z=1,Z=[];for(let i=0;i<23;i++){Z.push(z);z<<=1;if(z&2048)z^=poly;}ok(z===1&&new Set(Z).size===23,"root");
Z.push(0);const dec=Array(2048);const ins=A=>{const s=A.reduce((a,b)=>a^Z[b],0);ok(!dec[s],"decoder");dec[s]=A;};
ins([]);for(let a=0;a<q;a++){ins([a]);for(let b=a+1;b<q;b++){ins([a,b]);for(let c=b+1;c<q;c++)ins([a,b,c]);}}
const even=A=>A.length%2?[...A,I]:A;
const tr=x=>x===I?I:m(x+1),inv=x=>x===I?0:x===0?I:m(-iv(x));
function action(g){const a=dec.map(A=>even(A).reduce((s,b)=>s^Z[g(b)],0));ok(new Set(a).size===2048,"permutation");for(let s=0;s<2048;s++){let b=0;for(let j=0;j<11;j++)if(s>>j&1)b^=a[1<<j];ok(a[s]===b,"linear");}return a;}
const trans=action(tr),inver=action(inv);
function act(s,g){return even(dec[s]).reduce((t,b)=>t^Z[g(b)],0);}
function centre(s,p){
 const h=x=>p===I?x:x===p?I:x===I?0:m(-iv(m(x-p)));
 const A=dec[act(s,h)];const c=m(A.reduce((a,b)=>a+b,0)*iv(A.length));
 return p===I?c:c===0?I:m(p-iv(c));
}
const hist={};
function cycles(f){
 const used=new Set(), lengths=[];
 for(const j of R){
  if(used.has(j))continue;
  const cur=new Map();let k=j;
  while(!used.has(k)){cur.set(k,cur.size);used.add(k);k=f[k];}
  if(cur.has(k))lengths.push(cur.size-cur.get(k));
 }
 return lengths.sort((a,b)=>a-b).join(",");
}
const C=[null];const parts={};
for(let s=1;s<2048;s++){
 const f=R.map(p=>centre(s,p));C.push(f);
 const key=even(dec[s]).length+":"+new Set(f).size+":"+cycles(f);hist[key]=(hist[key]||0)+1;
 const A=dec[s];const cls=A.length===3?(A.every(a=>A.filter(b=>Q.has(m(b-a))).length===1)?"cyclic":"transitive"):String(A.length);
 parts[f[I]]??={};parts[f[I]][cls]=(parts[f[I]][cls]||0)+1;
}
for(let s=1;s<2048;s++)for(const p of R){ok(C[trans[s]][tr(p)]===tr(C[s][p]),"equiv T");ok(C[inver[s]][inv(p)]===inv(C[s][p]),"equiv S");}
const orb={};const seen=new Set([0]);for(let s=1;s<2048;s++){if(seen.has(s))continue;let queue=[s];seen.add(s);for(const u of queue)for(const v of [trans[u],inver[u]])if(!seen.has(v)){seen.add(v);queue.push(v);}const k=even(dec[s]).length+":"+queue.length+":"+new Set(C[s]).size+":"+cycles(C[s]);orb[k]=(orb[k]||0)+1;}
for(const x of Object.values(parts))ok(x["1"]===1&&x["2"]===11&&x.cyclic===22&&x.transitive===55,"55:34");
globalThis.result={hist,parts:parts[0],orb};

const note=[];
const vis=new Set([0]);for(let s=1;s<2048;s++){if(vis.has(s))continue;let queue=[s];vis.add(s);for(const u of queue)for(const v of [trans[u],inver[u]])if(!vis.has(v)){vis.add(v);queue.push(v);}
const ix=queue.filter(t=>C[t][I]===0);
const A=dec[s];note.push([s,A,queue.length,new Set(C[s]).size,cycles(C[s]),ix.length,ix.reduce((o,t)=>{const A=dec[t], k=A.length===3?(A.every(a=>A.filter(b=>Q.has(m(b-a))).length===1)?"cyclic":"transitive"):String(A.length);o[k]=(o[k]||0)+1;return o;},{})]);}
globalThis.note=note;

const types=[];let bad=0;
for(let s=1;s<2048;s++){
 let a=0;for(const p of R){
 const h=x=>p===I?x:x===p?I:x===I?0:m(-iv(m(x-p)));
 const A=dec[act(s,h)];
 if(A.length===3&&!A.every(x=>A.filter(y=>Q.has(m(y-x))).length===1))a++;
 }
 types[a]=(types[a]||0)+1;bad+=Math.min(a,24-a);
}
ok(types[0]===529&&types[16]===759&&types[24]===759&&bad===6072,"puncture-loss");

console.log(globalThis.result,globalThis.note,{types,bad});
```
