# Erdős #151: S3 ribbon holonomy, planar strict-opposition closure, and a Heawood torus costing exactly two corrections

2026-12-22. This extends the [triangular-pinch ribbon dictionary](https://github.com/eliottcassidy2000/math/blob/18a5300cb6e148236f5d1b2be724488dbd606ed8/research/shannon-erdos151-triangular-pinch-ribbon-and-square-low-edge-coupling.md). We solve its strict high-side opposition interface on the sphere; give a finite-cover holonomy criterion in all genera; and show a sharp, genuinely topological two-correction obstruction on the torus even though every ribbon circuit is even. No arbitrary lower-page triangles or full #151 are claimed.

## 1. Ribbon interpretation
Consider a fully pinched cubic triangular-module graph H, with its named pairs of angles glued along each edge. Give each module a tiny triangular dual face; sewing the two angle pairs across an edge identifies the two dual corners of that edge. Equivalently thicken the signed ribbon graph and cap its boundary circuits to get a closed surface Sigma, allowing twists/nonorientability. The dual triangle complex K has one triangle per module, and one dual vertex per ribbon circuit. Corner occurrences are retained even if identifications happen. A boundary circuit of length L in the ribbon is the length-L link at that dual vertex. We need binary colors on angle occurrences, NAE on each module triangle, OPPOSITE on each of the two identified angle pairs across every pinch edge. Call this strict opposition (no low-side edge is used to protect a mixed pinch triangle).

### Bipartite gauge
If H is bipartite let epsilon(v) be its 0/1 vertex bipartition. Set angle color at (module v, dual vertex f) equal to epsilon(v) xor b(f). Along a sewn angle pair epsilon flips, so opposition holds iff the b-label is unchanged along the entire ribbon circuit. Conversely every strict-opposition coloring has exactly this form, since the parity gauge turns all opposition equations into equality. The module NAE condition becomes exactly a weak two-coloring of the actual dual triangle corners (no monochromatic triangular face). This is an equivalence, not merely a sufficient condition.

## 2. A flat S3 connection and a 2 x 3 cover
Suppose every ribbon circuit is even. Propagate three distinct labels 0,1,2 on the corners of a starting dual triangle. Across a dual edge retain the two matched corner labels, assigning the remaining label to the third corner. Each crossing is a bijection on 3! local frames. Around a dual vertex, its own label stays fixed, and the other two alternate; the monodromy is the identity exactly when the link length is even, as assumed. Thus all elementary surface relators have trivial transport, defining a homomorphism rho:pi_1(Sigma)->S3 (up to conjugacy). This construction uses actual paired corners; arbitrary relabeling of one marked module changes the transport description, not its conjugacy class.

Separately the constant 1 value on primal edges is an F2 cocycle chi, because every face boundary has even length. It vanishes identically on closed paths iff H is bipartite. On the universal cover, choose the propagated three labels and the vertex parity epsilon. Any nonconstant binary map b:{0,1,2}->F2 gives a strict opposition coloring epsilon xor b(label): each triangle has all three labels, so is NAE. Such a coloring descends through a subgroup L of deck transformations whenever chi|L=0 and rho(L) fixes a distinguished label (choose b its indicator). The index of ker chi is at most two; in that subgroup a label stabilizer has index at most three. Hence **every even-circuit ribbon interface has a strict-opposition coloring on a cover of degree at most six**. On bipartite H the cover degree is at most three. This is an existence result for the abstract interface lifted to a cover, not a physical lift of the rest of G.

On the base, this particular three-label palette descends exactly when chi=0 and rho has a fixed label: an odd parity transport cannot permute a nonconstant binary palette with its complement because the two color classes have unequal sizes 1 and 2. Conversely a fixed label and global parity give the coloring. No necessity for arbitrary two-colorings is claimed on higher-genus bases.

**Planar closure:** on the sphere rho and chi vanish by simple connectivity. If even-circuit H has a spherical ribbon embedding, the strict opposition interface is therefore always solvable. This is also the classical three-color transport of an even triangulation, expressed on the physical pinch corners. In this class every cross-pinch triangle is protected by its two high colors without using any low-side correction. The other low-page triangles of the original host still need treatment.

## 3. Exact toroidal obstruction: cyclic double Fano / Heawood ribbon
Take seven dual vertices Z/7. Use two oriented triangle families
```
P_i=(i,i+1,i+3), N_i=(i,i-1,i-3), i in Z/7.
```
Each unordered pair occurs exactly once in each family (the three cyclic signed differences in P are 1,2,4; N reverses them). They are distinct sets of seven triangles. The link at each vertex is the union of two disjoint perfect matchings on the other six sites; hence a 6-cycle. The oriented triangles give opposite edge orientations across common sides. V=7,E=21,F=14, chi=0, so this is a closed connected orientable torus triangulation. Its cubic dual H is bipartite: P_i adjacent N_{i+1},N_{i+3},N_{i+4}, the cyclic incidence graph of a Fano difference set, i.e. the Heawood graph. It has girth six. Every ribbon circuit has length SIX, so there is no odd circuit.

Nevertheless the strict interface is impossible. By the bipartite gauge any strict coloring would 2-color the seven dual vertices with no monochromatic P_i. This is impossible even for the first Fano plane alone: each pair belongs to exactly one of seven lines. If no line monochromatic, each line has exactly one monochromatic pair, total seven. But a partition of seven vertices into two colors has at least binom(3,2)+binom(4,2)=9 monochromatic pairs. Contradiction. Thus even ribbon circuits are insufficient in positive genus. In this example rho is transitive, since a fixed label would give a coloring. The fundamental group of the torus is abelian, so the transitive image in S3 is exactly C3. The three-sheet palette cover solves it, and no degree-one/two palette cover can fix a label. This is a literal third-order phase obstruction, not just a numerical 3/6 echo.

### Exactly TWO lower-side corrections suffice and are necessary
Gauge by the bipartition of the Heawood H. Assign one binary color to each of the seven dual vertices globally, coloring four sites one and three zero. In either Fano system exactly one triangle is monochromatic: the number m of such triangles satisfies 9=7+2m, since mixed lines contribute one monochrome pair, monochrome lines three. Choose the four color-one sites to be the union of a P and N triangle sharing a side (their union has four distinct vertices); the two chosen triangles are the only bad ones. Flip the angle at one of their shared dual vertices in BOTH bad triangles. These two occurrences are adjacent in the six-cycle ribbon circuit at that vertex, by the retained shared side. Each formerly monochrome triangle becomes NAE; every other stays unchanged. Exactly two circuit adjacencies lose equality (the ends of a consecutive length-two run), hence precisely two high-side opposition violations before gauge. No single violation can occur in an even closed circuit: equality violations have even parity. Since zero violations impossible, minimum total is exactly TWO. Heawood has girth six, so by the square coupling theorem the two involved low closing edges are distinct; both can be colored to protect the corresponding mixed pinch triangles in this interface. This asserts no legality in unrelated lower-page triangles.

The torus construction is a ribbon-interface example, not an assertion that this whole pinch graph is realized by a minimal physical max-degree-nine host. It establishes a real obstruction to proving the strict interface using only parity of the ribbon circuits.

## 4. Small independent checks
```js
const P=Array.from({length:7},(_,i)=>[i,(i+1)%7,(i+3)%7]),N=Array.from({length:7},(_,i)=>[i,(i+6)%7,(i+4)%7]);
let E=new Map;for(let [j,T]of P.concat(N).entries())for(let i=0;i<3;i++){let a=T[i],b=T[(i+1)%3],k=[a,b].sort((x,y)=>x-y).join();if(!E.has(k))E.set(k,[]);E.get(k).push([j,a,b])}
if(E.size!==21||[...E.values()].some(z=>z.length!==2||z[0][1]!==z[1][2]||z[0][2]!==z[1][1]))throw Error('orientation');
for(let v=0;v<7;v++){let e=P.concat(N).filter(t=>t.includes(v)).map(t=>t.filter(x=>x!==v)),S=new Set([e[0][0]]);for(let k=0;k<6;k++)for(let [a,b]of e)if(S.has(a)||S.has(b)){S.add(a);S.add(b)}if(S.size!==6||e.length!==6)throw Error('link')}
function mono(t,s){return t.every(x=>(s>>x&1)===(s>>t[0]&1))}
if([...Array(128).keys()].some(s=>P.every(t=>!mono(t,s))))throw Error('Fano');
let T=P.concat(N),i=0,j=8; // P0={0,1,3}, N1={1,0,5}
let s=T[i].concat(T[j]).reduce((r,x)=>r|(1<<x),0),bad=T.map((t,k)=>mono(t,s)?k:-1).filter(k=>k>=0);
if(bad.join()!=='0,8')throw Error('bad faces');
let bits=T.map(t=>t.map(x=>s>>x&1));bits[i][T[i].indexOf(0)]^=1;bits[j][T[j].indexOf(0)]^=1;
if(bits.some(a=>a.every(x=>x===a[0])))throw Error('NAE');
let err=0;for(let z of E.values()){let[a,b]=z.map(x=>x[0]);for(let x of z[0].slice(1))if(bits[a][T[a].indexOf(x)]!==bits[b][T[b].indexOf(x)])err++}
if(err!==2)throw Error('correction count');
console.log({vertices:7,edges:21,faces:14,badFaces:bad,minimumCorrections:err})
```
Exact expected receipt: 7,21,14, badFaces [0,8], minimumCorrections 2.

## 5. Three old structural lenses
- [June THM-479 pair-orbit holonomy and A049313 odd/even-level branch split](https://github.com/eliottcassidy2000/math/commit/c5b4e6a98edbbb008062ca57789b4d8b69e0f2f0): retain parity transport separately from the local labels; aggregate orbit count loses the obstruction.
- [June THM-438 genus-zero ribbon-route failures and free cumulant loop](https://github.com/eliottcassidy2000/math/commit/561f4c0748113fa04182a59ea61ee960e16f4d21): not all ribbon decompositions have the same genus, so here actual marked surface and flat transport are essential.
- [March snarks-as-primes, Petersen as 2 and cubic graph multiplication](https://github.com/eliottcassidy2000/math/commit/1e11f50c5c6ae8ec924da13c50053dddac44a6b4): the Heawood toroidal dual has a new, different exact obstruction to a physical binary phase; it is not a snark or a failure of proper cubic edge-colorability.

This gives a topological proof of the spherical high-interface class, exact cover descent barrier, and an even-circuit toroidal two-correction example. General #151 remains open.
