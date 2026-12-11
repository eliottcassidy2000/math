# Nonplanar overlap boards attain the sharp blue moment budget

In the marked blue-tournament reader, one induced circuit of the overlap graph reads one parity of independent edge signs. Euler's prism and tetrahedron boards attain the smallest subcubic board supporting \(m\) such readings independent on every proper subdeck but dependent on the full deck. **Planarity is not forced by this sharp vertex budget:** for every \(m\ge5\) a *nonplanar* cubic board attains the same \(2m-4\) marked triangle orbits. The first topological distinction appears in a different readout: at sharp vertex budget the least possible sum of the selected circuit lengths is \(6m-12\); for nonplanar boards it is exactly \(6m-10\). Thus only two additional edge traversals are needed at every order.

The overlap graph is a signed constraint graph on named mirror pairs of tournament cycles, not the complete tournament or an A000568 isomorphism invariant by itself. It is physically realized by directed triangle orbits using [Hadamard's independent link construction](hadamard_blue_tournament_exact_mirror_xor_20261211.md): each edge of our cubic board reserves a mirror pair, no private pairs are needed, and the independent fair signs determine which endpoints are used. An induced circuit \(C\) gives normalized reading \(1+\prod_{e\in C}\sigma_e\). Independent fair edge signs make a set of these readings independent exactly when their incidence vectors are independent over \(\mathbf F_2\). Extra unmarked cycles after filling the tournament are not controlled here.

## The topological lower bound

Call \(C_1,\ldots,C_m\) minimal when their only nonzero binary relation is their full sum. Their union is connected: if it had several components, each component's proper subdeck would already sum to zero. Its cycle rank is at least \(m-1\). For a connected subcubic graph on \(2m-4\) vertices this forces every vertex to be cubic, with \(e=3m-6\) and cycle rank \(m-1\). Every used edge has positive even multiplicity, so \(\sum_i |C_i|\ge2e=6m-12\). The planar examples are supplied by the facial cycles of the tetrahedron and prism.

If equality holds, attach a disk along each circuit. Along every edge exactly two disks are attached. At a vertex the three counts of turns between each pair of incident edges are each one: writing \(x_{12},x_{13},x_{23}\) for the counts, every sum of two is 2. The link at the vertex is therefore a single triangle. Together with the two disks along each edge this gives a connected closed surface, with Euler characteristic \(v-e+m=2\), hence a sphere. In particular the graph is planar. Any nonplanar graph at the sharp vertex count must spend at least two more traversals (one edge with multiplicity at least four).

## Achieving exactly that excess

Start at \(m=5\) with \(K_{3,3}\), with each side indexed \(0,1,2\). Use five four-cycles given by deleting one index on each side, with deletion pairs
\[
          (0,1),(0,2),(1,1),(1,2),(2,0).
\]
Every edge is used twice except \((2,0)\) between the two sides, which is used four times. The five vectors sum to zero and no proper nonempty subset does: no two vectors coincide and no three can sum to zero (that would make the complementary two equal), and four would leave the last vector zero. Each selected square is induced. All vertices off that one exceptional edge are available for the next move.

At a vertex \(v\) whose incident edges are all used twice, replace \(v\) by a triangle, using one port at each of its three neighbors. Each old circuit through \(v\) now uses the triangle edge joining its two ports. These lifted circuits are induced: the unused third port does not appear, and every old edge between remaining vertices is unchanged. There is one use of each of the three old turn types, by the same local count as above. Thus each new triangle edge is used once by the lifted circuits. Add the triangle as one further reading to make those three multiplicities two. No other edge multiplicity changes; any of the new vertices can be used again.

Under contraction of that triangle, the old circuit vectors project to themselves and the new vector projects to zero. A relation must project to either no old circuits or all old circuits. The former forces also no new triangle; the latter forces it, because the lifted circuits sum exactly to the triangle. Thus the enlarged family again has exactly the full relation. The original \(K_{3,3}\) remains a minor, and each step adds two vertices, three edges and one reading. This proves sharpness of both counts simultaneously. In particular the nonplanar and planar sharp boards have precisely the same joint distribution of the marked sign readings (uniform over the single even-parity constraint), although the least summed perimeters differ.

## A local unfolding classifies every single-excess board

In fact every sharp board with \(\sum |C_i|=6m-10\) has a **single-square planar unfolding**. Let \(uv\) be the unique fourfold edge. Its four marked circuits are distinct. The other two edges at \(u\) partition the four circuits using \(uv\) into two pairs; the same happens at \(v\). This follows from the turn equations for multiplicities \((4,2,2)\): each turn involving \(uv\) is used twice and the turn between the two other edges is unused.

The two partitions of the four circuits cannot be identical as unordered partitions. Otherwise split \(u,v\) into two ports each, and replace \(uv\) by two edges each carrying its matched pair. Every circuit lifts and every edge is then used exactly twice. The split ports have degree two and their links are two-edge circles, so filling the circuits again gives a closed surface. It must be connected: any component would have marked faces, and summing its faces and projecting back to the old graph would give a forbidden proper relation if there were two components. But the split adds two vertices and one edge without adding faces, giving Euler characteristic 3, impossible for a connected closed surface.

Hence the partitions cross: each pair at \(u\) meets each pair at \(v\) in exactly one circuit. Again split the endpoints into ports, but now replace the four occurrences of \(uv\) by four distinct edges, one for each crossing. These form a square on the ports. Each is used once by an old circuit; add the square as one new face. At every cubic vertex the link is now a triangle; the connected filled graph is a closed surface. This time the changes are two vertices, three edges, and one face, so the surface has Euler characteristic 2. **The unfolding is planar with a marked square face**, whose opposite vertices are the pairs of ports at \(u\) and \(v\).

This also embeds the original graph in the projective plane. Replace the open square face by a Möbius band and connect its two alternating opposite-port pairs by disjoint arcs. For instance in the rectangle model of the band these are two vertical segments at distinct positions; their endpoints alternate along the single boundary. Keep one of the boundary edges, discard the other three, and contract the two added arcs. The retained edge is \(uv\). Thus if the original graph is nonplanar its nonorientable genus is exactly one. The classification uses the exact excess and the full parity relation, not merely the same joint law on an unspecified larger support.

## Research lineage and checks

The proof uses the same distinction between rational loss and integral resource as [S132's exact blue fold](../../00-navigation/S132.md), and the distinction between an unmarked target and its common interface from [S231](../../00-navigation/S231.md). The surface test echoes [S60's topology behind a discrete geometry](../../00-navigation/S60.md), but does not assert a K3 correspondence. The only recovered information here is planarity when the minimal summed-perimeter equality holds; the sign-moment law alone does not recover it. The replay constructs each nonplanar board from 5 through 80 readings and checks its full binary rank, total relation, inducedness and the unique fourfold edge.

```js
let E=[],F=[];
for(let i=0;i<3;i++)for(let j=3;j<6;j++)E.push([i,j]);
for(const k of [1,2,4,5,6]){
 const l=[0,1,2].filter(i=>i!==Math.floor(k/3)),r=[3,4,5].filter(j=>j!==3+k%3);
 F.push([l[0],r[0],l[1],r[1]]);
}
const ekey=(a,b)=>a>b?b+','+a:a+','+b;
function expand(E,F,v){
 const n=Math.max(...E.flat())+1;
 const N=E.filter(e=>e.includes(v)).map(e=>e.find(a=>a!==v)),p=new Map(N.map((x,i)=>[x,[v,n,n+1][i]]));
 const ee=E.map(([a,b])=>a===v?[p.get(b),b]:b===v?[a,p.get(a)]:[a,b]);
 const tri=[v,n,n+1];for(let i=0;i<3;i++)ee.push([tri[i],tri[(i+1)%3]]);
 const ff=F.map(C=>C.flatMap((x,i)=>x!==v?[x]:[p.get(C[(i+C.length-1)%C.length]),p.get(C[(i+1)%C.length])]));
 ff.push(tri);return [ee,ff];
}
function check(E,F){
 const I=new Map(E.map(([a,b],i)=>[ekey(a,b),i])),mu=E.map(()=>0), b=[];
 const n=Math.max(...E.flat())+1,m=F.length;
 if(n!==2*m-4||E.length!==3*n/2||I.size!==E.length)throw Error("size");
 for(let x=0;x<n;x++)if(E.filter(e=>e.includes(x)).length!==3)throw Error("degree");
 let rank=0,all=0n;
 for(const C of F){
  const set=new Set(C); if(set.size!==C.length||E.filter(([a,b])=>set.has(a)&&set.has(b)).length!==C.length)throw Error("induced");
  let a=0n;for(let i=0;i<C.length;i++){const j=I.get(ekey(C[i],C[(i+1)%C.length]));if(j===undefined)throw Error("nonedge");a|=1n<<BigInt(j);mu[j]++;}
  all^=a;
  for(let j=E.length-1;j>=0&&a;j--)if(a>>BigInt(j)&1n){if(b[j])a^=b[j];else{b[j]=a;rank++;break;}}
 }
 if(rank!==m-1||all||mu.filter(x=>x===4).length!==1||mu.some(x=>x!==2&&x!==4))throw Error("relation");
 const f=E[mu.indexOf(4)];return Array.from({length:n},(_,x)=>x).find(x=>!f.includes(x));
}
for(let m=5;m<=80;m++){const v=check(E,F);if(m!==80)[E,F]=expand(E,F,v);}
console.log('76 exact nonplanar rank/induced-cycle/perimeter checks passed');

```
