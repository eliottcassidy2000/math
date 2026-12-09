# From the 64 order-five tilings to six tournament probes

**PROVED:** a marked cube correspondence, a classification of all coordinate chambers on which one cyclic-triple panel is a bijection, an explicit six-cycle chamber with a common Hamiltonian path, and an obstruction for every fixed-star deletion chamber. **FINITE-EXACT:** the old Rule 30 six-bit encoder sends the four possible complement mutations to four distinct masks with the same normalized frequencies on blue and black lines, and its blue stratum has full affine span. Nothing here identifies unmarked tournament classes, cyclic-triple topology on general inputs, or the single-seed Rule 30 trace.

**Inheritance.** Combine the [six-probe Rule 30 decoder](rule30_six_bit_optimal_context_compression_20261209.md) and [its fifteen duads](rule30_cusp_axes_fifteen_comparison_dictionary_20261209.md) with [the six-vertex entropy-panel classification](tournament_entropy_six_probe_panels_20261202/README.md) and [the metagraph tiling/path inverse, THM-781](../../01-canon/theorems/THM-781-hamiltonian-path-inverse-metagraph-fibre.md). Keep local flips distinct from complement lines as in the [metagraph address audit](tournament_tiling_metagraph_address_codex_S4.out). The [Petersen marking](marked_pair_quintic_resolvent_six_layers_fermat_platonic_20261208.md) and the [two-duad bypass](disjoint_duad_square_six_vertex_bypass_20261208.md) supply the existing matching vocabulary. The new comparison uses a moving orientation with a fixed named path, not an unmarked symmetry of an individual tournament.

## 1. The six-coordinate cube is before quotienting

Fix \(1\to2\to3\to4\to5\). The remaining arcs, in order, are
\[
13,\ 14,\ 15,\ 24,\ 25,\ 35 .
\]
Take their six bits to be the Rule 30 sites \(a,b,c,d,e,f\), in that order. This identifies the 64 contexts with the 64 fixed-path tilings, taking each coordinate flip to a single tile flip and their sum to literal tiling complement. There are 192 local edges and 32 complement lines. The 12 unmarked classes (10 after merging converse) are not the 64 contexts. Their inverse data are path markings modulo automorphisms, not a small substitute for the six input bits.

The chord map \(ij\mapsto i(j-1)\) also identifies the six tile positions with the edges of a tetrahedron, without saying that the chord graph on the five original vertices is a tetrahedron. In the lexicographic order above, path reflection exchanges coordinates \(1\leftrightarrow6\) and \(2\leftrightarrow5\) and fixes \(3,4\). Thus there are eight blue lines, exactly the antipodal pairs with \(a=f\) and \(b=e\).

## 2. The cubic pair selects a particular six-vertex panel

The old topology decoder uses the 31 cut entropies plus a fixed family of six cyclic-triple probes built from a partition into pairs and a directed triangle on the three pairs. The two Rule 30 cubic supports \(135,136\) force, not merely fit, one arrow in that template: take their common pair \(A=13\) as source, their two remaining sites \(B=56\) as target, and the unused pair \(C=24\). The only cyclic order using that arrow is \(A\to B\to C\to A\). The six ordinary cyclic-triple probes are then
\[
135,\ 136;\qquad256,\ 456;\qquad124,\ 234.
\]
More generally any two distinct triples with two sites in common determine a unique panel containing them as the two outputs of one arrow. Of the four inherited Rule 30 minimum repairs of the full second jet, exactly \(135/136\) and \(145/146\) have this two-site intersection; the mixed repairs do not specify a single arrow in this way.

This is equality of *supports* for two probes, not equality of the measurement formulas. The triple \(135\) in a tournament asks whether a directed triangle is cyclic. The Rule 30 probe \(D_{135}\) takes the XOR over eight neighboring contexts. All twenty cubic derivatives by themselves do not suffice: masks 48 and 50 have the same entire order-three-only profile. The other four members of the optimal Rule 30 panel really do use lower order.

## 3. A tournament chamber in which the six probes are independent

For an arrow from a fixed oriented pair \(u\to v\) to another pair, and one target vertex \(w\), the probe is 1 iff \(v\to w\to u\). With the internal pairs fixed and no exterior restrictions, the six probe bits can be independently realized: their two-cross-edge tests are disjoint. A bit 1 selects one cross pattern, while bit 0 allows three. With the internal arcs also allowed to vary, a word of weight \(k\) has exactly \(8\cdot3^{6-k}\) labeled realizations. Thus the output is not a uniform cube under the uniform measure on all labeled tournaments. A marked subcube can instead make it uniform.

**Chamber classification.** Consider any six-dimensional coordinate face of the labeled tournament cube, that is, fix nine arc directions and leave precisely six free. The panel is a bijection to \(\mathbb F_2^6\) iff:

1. all three internal pair arcs are fixed;
2. for every target vertex of each of the three arrows, exactly one of its two edges to the source pair is free, and the other is fixed in the direction needed to complete the cyclic triple.

Indeed, each of the six responses of a bijection must be balanced. A cyclicity test with zero free edges is constant, with two or three free edges its positive proportion is \(1/4\), and with one free edge it is balanced exactly when the fixed two arrows form a directed path. Every output therefore reads exactly one free edge up to complement, and these edges must be different. An internal pair edge occurs in two probes and cannot be free. Each interpair edge occurs exactly once. This proves the necessity and sufficiency.

For a fixed orientation of the three pair arcs there are \(2^6\) such faces. Draw an auxiliary arrow from the chosen free source endpoint to each target. Every site has indegree one. If each interpair step matches the two sites bijectively, the product of the three matching permutations gives two 3-cycles when it is even and one 6-cycle when it is odd. There are four choices giving each of these cases. In every other case the free graph is connected with one 3-cycle and attached trees: directed cycles must go around all three pairs, and neither two 3-cycles nor a 6-cycle can occur without three bijective steps. Each weak component of the indegree-one graph has exactly one directed cycle.

**Explicit \(C_6\) face.** For \(A=13,B=56,C=24\) fix the nine arcs
\[
1\to3,\ 5\to6,\ 2\to4,\ 5\to1,\ 3\to6,\ 6\to2,\ 4\to5,\ 4\to1,\ 3\to2 .
\]
They contain the directed path \(1\to3\to2\to4\to5\to6\). The directions encoding bit 1 for the six triples in the displayed order are
\[
3\to5,\ 6\to1,\ 2\to5,\ 6\to4,\ 1\to2,\ 4\to3 .
\]
The undirected free edges form the cycle \(1,2,5,3,4,6,1\). Thus this is an actual 64-tiling face within the 1,024 fixed-path tilings at order six, not just an embedding into all labelled orientations. Identify the size-five tiling bits positionally with these six probe bits to preserve the local coordinate flips and simultaneous complement. Alternatively put the Rule 30 answers \(D_{135},D_{136},D_1,D_2,D_{13},D_{14}\) into these six positions to realize the six-bit decoder in tournament readings. This second map is nonlinear in the original context and changes the expression of the moves. Also, reversal of the six free edges is complement *within the face*, not the full ten-tile complement of the order-six path cube: the latter reverses four more edges and exits the face.

**Why deletion is not the realization.** There is no bijection of this kind on a six-free-arc chamber obtained by freezing the star of one vertex (as in fixing all additional edges when attaching a sixth vertex to a path-labelled five-tiling). In the panel's directed triangle of pairs choose the incoming arrow to the pair of this fixed vertex \(w\). The probe consisting of \(w\) and that arrow's source pair is constant: both edges incident to \(w\) are fixed, and the source-pair arc must be fixed by the classification. This obstruction is independent of which star is fixed, the path choice, and the frozen orientations. A balanced encoding by this panel needs a redistributed chamber, such as the six-cycle face.

## 4. The nonlinear observer does not preserve the literal complement mask

Let \(P(w)=(D_1,D_2,D_{13},D_{14},D_{135},D_{136})G_3(w)\). Recover the tiles with the previously proved inverse before taking the metagraph quotient. To see quantitatively why this matters, pack output bit \(i\) at \(2^{i-1}\). Then the increment \(P(w)+P(w+\mathbf1)\) is one of four masks:
\[
\begin{array}{c|rrrr}
\text{increment} &49&51&61&62\\\hline
\text{blue lines}&3&1&2&2\\
\text{black lines}&9&3&6&6
\end{array}
\]
Each antipodal line counts once. No invertible affine relabeling of the answer bits can make these four increments one fixed increment. Their normalized frequencies agree on blue and black: the increment alone carries no information about line colour. This independence has an algebraic reason: in the triangular formulas the two front input coordinates \(a,b\) appear only as linear pivots in different first derivatives, so their contribution to the increment is constant. For each fixed \((c,d,e,f)\), exactly one of the four \((a,b)\) choices gives \(a=f,b=e\), independently of that increment. The 16 blue endpoints are an affine 4-flat in the input, but their answer words have full affine span (one affine basis is the seven words \(63,52,58,48,19,30,32\)). This is a concrete example in which the marked transported relation, rather than the bit count or even the complement-difference statistics, recovers the original geometry.

## Replay

Run the following as plain JavaScript. It verifies the path and all probe words on the six-cycle face, the all-cubic collision, and the new complement and blue-stratum data.

~~~js
const R=n=>Array.from({length:n},(_,i)=>i);
const wt=x=>x.toString(2).replace(/0/g,"").length;
const name=b=>R(6).filter(i=>b>>i&1).map(i=>i+1).join("")||"v";
const G=R(64).map(w=>{let a=[0,...R(6).map(i=>w>>i&1)];for(let t=0;t<3;t++)a=a.slice(0,-2).map((x,j)=>x^(a[j+1]|a[j+2]));return a[0];});
const d=R(64).map(b=>R(64).map(w=>{let v=0;for(let s=b;;s=(s-1)&b){v^=G[w^s];if(!s)return v}}));
const key=(S,w)=>S.reduce((u,b,i)=>u+(d[b][w]<<i),0);
const panel=[1,2,5,9,21,37],inv=[];
for(let w=0;w<64;w++)inv[key(panel,w)]=w;

const Q=[[[1,3],5],[[1,3],6],[[5,6],2],[[5,6],4],[[2,4],1],[[2,4],3]];
const fixed=[[1,3],[5,6],[2,4],[5,1],[3,6],[6,2],[4,5],[4,1],[3,2]];
const free=[[3,5],[6,1],[2,5],[6,4],[1,2],[4,3]];
const path=[1,3,2,4,5,6];
const assert=(v,m)=>{if(!v)throw Error(m)};
assert(path.slice(1).every((v,j)=>fixed.some(([s,t])=>s===path[j]&&t===v)),"fixed path");
for(const w of R(64)){
 const x=key(panel,w),bits=[x>>4&1,x>>5&1,x&1,x>>1&1,x>>2&1,x>>3&1];
 const arrows=new Set([...fixed,...free.map(([a,b],i)=>bits[i]?[a,b]:[b,a])].map(([a,b])=>6*a+b));
 for(let i=0;i<6;i++){
  const [[a,b],c]=Q[i];
  assert(Number(arrows.has(6*b+c)&&arrows.has(6*c+a))===bits[i],"triangle bit");
 }
}
const sig=w=>key(R(64).filter(b=>wt(b)===3),w);
assert(sig(48)===sig(50),"all-cubic collision");
const counts=[{},{}],blue=[];
for(const w of R(64)){
 const b=Number((w&1)===(w>>5&1)&&(w>>1&1)===(w>>4&1)), p=key(panel,w), g=p^key(panel,w^63);
 counts[b][g]=(counts[b][g]??0)+1;if(b)blue.push(p);
}
assert(JSON.stringify(counts)===JSON.stringify([{49:18,51:6,61:12,62:12},{49:6,51:2,61:4,62:4}]),"deck table");
const span=new Set([0]);for(const x of blue)for(const y of [...span])span.add(y^x^blue[0]);
assert(span.size===64,"blue affine span");
console.log("six-cycle chamber, all-cubic collision, complement strata and blue affine span checked");
~~~
