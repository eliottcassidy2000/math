# The Riesel doubling clock needs both Platonic markings

## From carousel to degree three

Start with the regular five-vertex tournament with arrows of steps 1 and 2. Its cyclic faces are F_i={i,i+1,i+3}, indices mod 5. They form a Möbius strip. One explicit model has strip vertices v_j=(j/5,(-1)^j) and consecutive triple faces, with the glide (x,y)→(x+1,-y), and labels 3j mod 5. Cone the step-1 boundary to a new vertex *, making faces G_i={*,i,i+1}. The closed triangulation is RP². This cap is a change of data, not a tournament extension: a cyclic G_i requires a 0→1 transition in the circle of new arc signs (with a choice of sign convention), and a circular five-letter word has at most two. That bound is attained.

The labeled dual has F_i adjacent to F_{i±2}, G_i, and G_i adjacent to G_{i±1}, F_i. This is the same Petersen presentation as the paired pentagon/pentagram of the Riesel mod-5 clock. The arithmetic move D exchanges rings: F_i↦G_{2i}, G_i↦F_{2i}. With the present marking, F forms a one-sided core and G bounds the dual face at *. In the orientation cover F lifts to a decagon, G to two pentagons. Thus D does not lift to this single dodecahedral cover, even just as a graph automorphism over D. To see the Platonic dual explicitly, replace the glide by (x,y)→(x+2,y) and cap both boundary components: the resulting two pentagons with poles and the zigzag belt are the icosahedron.

## Two markings and their least common cover

A marking here is a set of six distinct simple pentagons using each edge twice. The replay below checks all 12 simple pentagons and finds exactly two markings, complementary to one another. The capped map gives one, and D sends it to the other. Thus both really give projective-plane embeddings on the same labels. The automorphism group of the bare graph is S5 (the action on disjoint duads already gives 120 automorphisms, and replay gives no more). Exactly A5 preserves either marking, as the nontrivial permutation character on the two markings has kernel of index two. This gives a concrete tower comparison: with the marking the graph symmetry group is A5 and the first automorphism step gives S5, while after forgetting it the symmetry group starts at S5 and is already stationary.

Let w_A,w_B be the two mod-2 orientation characters on graph cycles. They vanish on the corresponding facial pentagons and each is nonzero. Their different values on F and G show independence, since D swaps the characters. The regular graph cover cut out by ker w_A ∩ ker w_B is therefore connected, has four sheets and 40 vertices, and maps onto each 20-vertex dodecahedral cover over the Petersen graph. Any connected graph cover factoring through both has fundamental group inside this intersection and at least four sheets. Unlike either two-sheet cover, the common cover admits lifts of every Petersen automorphism: odd ones swap the two character coordinates and even ones preserve them. D has four lifts, each of order exactly four, as the explicit voltage replay verifies. This is a common *graph* cover, not a four-sheet cover of one projective plane.

## Framing and the tiling analogy

In a standard circular tube with its radial/vertical frame, a straight-segment normal band invariant under literal rotation by 2π/5 has a line-angle map to R/πZ factoring through the fivefold quotient of the core circle. Its degree m (the half-twist count) is divisible by five. For a Möbius band m is odd. Conversely the angle mθ/2 realizes each odd multiple of five and axial rotation moves v_j to v_{j+1}; the boundary is T(2,m). The least magnitudes are ±5, the two mirror cinquefoils. The framing requirement matters: the abstract tournament does not choose chirality or even the twist magnitude without it.

The shared lesson with the Mondrian examples is to keep the gluing register explicit. In the [perfect hexagon](https://github.com/FreemanSlaughter/perfect-mondrian/tree/main/hexagon) three separately certified rhombus patches need disjoint shape inventories, while the [four-way junction](https://github.com/FreemanSlaughter/perfect-mondrian/tree/main/four-way-junction) records which pieces actually meet. A list of patch shapes alone certifies neither seam. Here the two mod-2 characters are the seam data missing from the bare dual graph. This is a finite symmetry result, not a Riesel cover or an elliptic-rank test.

Sources: [Shannon's cyclic-face classification](https://github.com/eliottcassidy2000/math/blob/f899e9ad56b3a1a5c27723409340b3d38450745c/research/shannon-tournament-surface-classification-and-mondrian-seam-homology.md), [Hadamard's paired clock](https://github.com/eliottcassidy2000/math/blob/58452d2dbe1096dfafc9d32f568c9c6aabaee46d/research/hadamard-five-point-doubling-clock-petersen-riesel-torus.md), and [earlier Platonic duality](https://github.com/eliottcassidy2000/math/blob/347ac1e9ffbcff780c408925eda04d87334f29f6/research/petersen-pentagon-xor-platonic-dual.md).

## Exact JavaScript replay

Expected: two complementary markings, 120 automorphisms with 60 fixing each marking, and lift orders [4,4,4,4]. The face voltage relations characterize the orientation characters: the embedded surface has H¹(RP²;F₂) of dimension one and the replay gives a nonzero class vanishing on its faces.

```js
const p=5, R=(i,j)=>5*i+(j+5)%5, E=new Set(), add=(a,b)=>E.add(Math.min(a,b)+':'+Math.max(a,b));
for(let j=0;j<5;j++){add(R(0,j),R(0,j+2));add(R(1,j),R(1,j+1));add(R(0,j),R(1,j));}
const key=(a,b)=>Math.min(a,b)+':'+Math.max(a,b), adj=(a,b)=>E.has(key(a,b));
let C=[];function walk(w){if(w.length===5){if(adj(w.at(-1),w[0])&&w[1]<w[4]) C.push(w);return;}for(let j=w[0]+1;j<10;j++)if(!w.includes(j)&&adj(j,w.at(-1)))walk([...w,j]);}for(let i=0;i<10;i++)walk([i]);
let ed=C.map(w=>w.map((a,i)=>key(a,w[(i+1)%5]))), P=[];
for(let m=0;m<1<<C.length;m++){let ids=C.map((_,i)=>i).filter(i=>m>>i&1);if(ids.length===6&&[...E].every(e=>ids.filter(i=>ed[i].includes(e)).length===2))P.push(ids);}
let autos=[];function visit(w){if(w.length===10){autos.push(w);return;} for(let i=0;i<10;i++)if(!w.includes(i)&&w.every((j,a)=>adj(i,j)===adj(a,w.length)))visit([...w,i]);}visit([]);
const ck=w=>w.toSorted((a,b)=>a-b).join(','), act=(g,L)=>L.map(i=>C.findIndex(w=>ck(w)===ck(C[i].map(j=>g[j])))).sort((a,b)=>a-b).join(',');
const d=Array.from({length:10},(_,j)=>R(1-Math.floor(j/5),2*(j%5)));

console.log({C,P,auto:autos.length,preserve:autos.filter(g=>act(g,P[0])===P[0].join(',')).length,d:act(d,P[0]),d2:act(d.map(j=>d[j]),P[0])});
let edges=[...E], bm=ed.map(z=>z.reduce((s,e)=>s|1<<edges.indexOf(e),0)), par=x=>{let r=0;while(x){r^=1;x&=x-1;}return r;};
let masks=P.map(L=>Array.from({length:1<<15},(_,x)=>x).find(x=>bm.every((b,i)=>par(b&x)===+!L.includes(i))));
let vals=edges.map((e,i)=>masks.reduce((v,m,j)=>v|((m>>i&1)<<j),0));
let swap=x=>((x&1)<<1)+(x>>1), dvals=edges.map(e=>{let [a,b]=e.split(':').map(Number);return vals[edges.indexOf(key(d[a],d[b]))];});
let g=[0];for(let t=0;t<10;t++)edges.forEach((e,i)=>{let[a,b]=e.split(':').map(Number), rhs=dvals[i]^swap(vals[i]); if(g[a]!=null)g[b]=g[a]^rhs;if(g[b]!=null)g[a]=g[b]^rhs;});
if(!edges.every((e,i)=>{let [a,b]=e.split(':').map(Number);return (g[a]^g[b])===(dvals[i]^swap(vals[i]));}))throw Error();
let orders=Array.from({length:4},(_,k)=>{const f=Array.from({length:40},(_,i)=>4*d[i>>2]+(swap(i%4)^g[i>>2]^k));let q=Array.from({length:40},(_,i)=>i);for(let n=1;n<=8;n++){q=q.map(i=>f[i]);if(q.every((v,i)=>v===i))return n;}});console.log({edges,vals,g,orders});
```
