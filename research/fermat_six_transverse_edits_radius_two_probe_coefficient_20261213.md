# Six transverse edits: the sharp radius-two direct-probe rate

For a known marked baseline, binary quotient dimension d≥2, and balanced rows over the 2^d colors, the sharp leading number of fixed edge probes per row to detect every nonempty set of at most six transverse edits is
```
(d+1)/2 − (d+1)/(2(2d³+2d²+2d+1)).
```
For d=3 this is **156/79**, sharp on a sequence of equal-color packets and asymptotically on powers of two. The result is about detecting against a known unchanged baseline; the same lower bound holds for deterministic adaptive detection by inspecting the unchanged branch. It does not settle exact finite rounding or randomized recovery.

## Circuits, low rows and two layers

The probe star at every row has rank d. Call degree-d rows low. Their local signatures are arbitrary subsets of their queried edges. At degree d+1 the signatures form a hyperplane, with one relation supported on the circuit: an edge outside the circuit permits a singleton, and two circuit edges permit an isolated pair. All cancellations below are over F₂. A signature at a repeated row means the XOR of the designated local signatures, and if this is zero that row is simply not edited.

Two lows cannot touch. If a degree-(d+1) row B touches a low, its port to that low is in its circuit (else two singleton edits cancel). It can touch only one low (else cancel a two-edge signature against the two low singletons). Call such a row B. Its port toward any neighboring row can be produced by a short arm on B's side: if outside B's circuit, use its singleton; if inside, pair it with B's low port and cancel that second edge at the low. This arm uses at most two edited rows. Two B rows cannot touch because combining the two arms cancels their common edge.

Call a degree-(d+1) row adjacent to B a C row. Its port toward any B must be in its circuit, otherwise combine a singleton there with B's arm. A C row can touch only one B, otherwise a pair signature combines with two B arms and uses at most five edited rows. In particular B and C are disjoint. A C row now has an arm of length at most three: use a singleton outside its circuit, or pair a circuit port with its port toward B and add B's arm. Two C rows cannot touch because combining their arms would cancel an edge with at most six edited rows. These arm arguments still work when low ancestors coincide: XOR the local signatures at that ancestor, and the chosen mutual edge still has a nonzero occurrence in the prescribed signatures at each of its two terminal rows.

## Counting, including high degrees

Let q be the row count, h=d+1 and S=2d³+2d²+2d+1. Write A,B,C for the low and two named layer counts, let H be the rows of degree s_v≥d+2, and P=Σ_H(s_v−h). At v∈H write a_v and b_v for its neighbors in A and B; write L_A=Σ_H a_v and L_B=Σ_H b_v.

We have dA=B+L_A and dB=C+L_B. The dC remaining ports on C rows must meet ordinary degree-h rows outside the three layers, or H; at H at most s_v−a_v−b_v ports are available. Thus
```
dC ≤ h(q−A−B−C)+P−L_A−L_B,
S A ≤ h q+P+2d(h L_A+L_B).
```
For every v∈H, h a_v+b_v≤(d²+d+1)(s_v−h). Here are all qualifications to simple degree counting:

- At s_v=d+2, any three allowed local coordinates support a nonzero signature (codimension two). Three low neighbors would hide it using at most four sites, so a_v≤2. If a_v=2, there cannot be even one B neighbor, since a signature on those three ports can be hidden by two lows and a B arm, plus v. For a_v≤1, h a_v+b_v≤2d+2≤d²+d+1; for a_v=2 the same bound follows from b_v=0.
- For d≥3 and s_v≥d+3, simply use h a_v+b_v≤h s_v and h(d+3)≤2(d²+d+1); the right bound grows faster thereafter.
- For d=2 and s_v=5, any four coordinates support a nonzero signature, so four low neighbors are impossible by a five-row cancellation. With a_v≤3, h a_v+b_v≤2a_v+5≤11≤14. At s_v≥6 the trivial inequality suffices.

Consequently S A≤h q+S P, while total degree is at least hq−A+P. This gives the stated lower bound.

## Sharpness via a bipartite colored cover

Take the d+1 circuit labels U=(e₁,…,e_d,Σe_i), indexed mod h. Build a type graph with h lows ℓ; dh first neighbors (k,a), with k mod h and 0≤a<d; d²h second neighbors (k,a,j), with 0≤j<d; and d³ outer types (a,j,t), with 0≤t<d. It has S vertices. Use the following edges and labels:
- (k,a) to ℓ=k−a, label U_(k+d).
- (k,a) to its child (k,a,j), label U_(k+j).
- (k,a,j) to all (a,j,t), label U_(k+j+1+t).

Every low gets d independent directions. Every other star gets precisely the full circuit. The type graph is simple and bipartite (low and second layer vs first and outer). Copy every type at each binary color, and at a coordinate g in a finite cyclic group. Each edge connects colors differing by its assigned label; in one orientation add to g a different power of two for each type edge, and in the reverse orientation subtract it. Take the group order greater than the sum of all powers assigned. Every base simple cycle has nonzero total displacement. A simple lifted cycle projects to a cyclically nonbacktracking walk, since each type edge lifts to a matching. A projected walk of length at most six must be a simple cycle: if it repeats a vertex, its two closed subwalks each have length at least four, since the base is simple, bipartite and an immediate reversal is forbidden. Thus the lifted graph has no cycle of length ≤6.

Different lows in the base are at distance at least six when connected, since each first neighbor and second neighbor has a unique parent, and the only links out of those trees are via the outer types. The same holds for distinct lifted lows over the same type: a shortest path of length ≤5 projecting back to its low type would stay in that low's induced first-and-second-neighbor tree, since reaching an outer vertex and returning needs at least six steps. It therefore would project to a walk with an immediate reversal, impossible for a shortest lifted path. Thus all lows are at mutual distance at least six.

A cancelled edit set's activated subgraph has positive even degree at each edited nonlow row. It must contain a cycle or a path between lows. These need at least seven edited sites. Every type lift has the claimed coefficient, since only lows have degree d and their fraction is h/S. For balanced sizes not divisible by the chosen packet, fill the bounded remainder by full graphs on sufficiently many copies of the color set (take at least ceil(6/2^(d−1)) copies per color so every edit toggles at least six incident edges). If needed, absorb one full packet into this bounded remainder so that the full graph has enough copies of each color. This gives a uniform O_d(1) rounding overhead.

For orientation, see [Euler's five-edit rate](https://github.com/eliottcassidy2000/math/blob/aeaa96cd5b1484c71458495570e7239f8a587036/research/five_edit_scalar_probe_rate_residue_rings_20261213.md) and [the four-edit construction](https://github.com/eliottcassidy2000/math/blob/2dd45dd90125ef116b9fd42d64f5e6820929f5d3/research/fermat_four_transverse_edits_girth_probe_coefficient_20261213.md). The result is binary; no claim here for odd-prime zero masks or general residue rings.

## Compact two-coordinate cover and exact replay

The enormous cyclic group above is unnecessary for this type graph. Any cycle of length ≤6 stays in a single complete bipartite block of second-neighbor and outer types with fixed (a,j). Indeed distinct first-neighbor vertices communicate through those blocks by paths of length at least four, and only between identical a. A cycle visiting a first-neighbor but no low must traverse two such paths (one cannot return to the same first-neighbor through a single block, since it has exactly one second-neighbor in that block). A two-step path through a low, on the other hand, connects distinct a's, so cannot return in one block segment. Two low passages would already require two block segments, hence length at least twelve. This proves the short-cycle assertion.

Give each C–D type edge the auxiliary voltage (κ_k τ_t, κ_k τ_t²) in F² for a finite field F of order at least d+1, with distinct κ tags for k and τ tags for t, and all other voltages zero. For a four-cycle the first coordinate is nonzero. For a six-cycle the three outer tags are distinct. If both voltage coordinates vanished, the three differences of consecutive κ tags would have vanishing moments of orders 0, 1, 2 (order zero telescopes). A Vandermonde matrix is invertible, so all three differences would be zero, impossible on the simple cycle. This gives a packet with S·2^d·|F|² rows, and at d=3, F=F₄ gives **10,112 rows and 19,968 reads**. The code checks the row degrees, basis/circuit signatures, absence of 4 and 6 cycles and low-to-low distance across the full packet.

```js

function F(a,b){let z=0;for(;b;b>>=1){if(b&1)z^=a;a<<=1;if(a&4)a^=7;}return z;}
const S=[1,2,4,7],N=10112,G=Array.from({length:N},()=>[]);
const V=(t,x,g)=>(8*t+x)*16+g;
function add(a,b,f,v){for(let x=0;x<8;x++)for(let g=0;g<16;g++){
 const l=V(a,x,g),r=V(b,x^f,g^v);G[l].push(r);G[r].push(l);
}}
for(let k=0;k<4;k++)for(let a=0;a<3;a++){
 const B=4+3*k+a;add(B,(k+4-a)%4,S[(k+3)%4],0);
 for(let j=0;j<3;j++){
  const C=16+9*k+3*a+j;add(B,C,S[(k+j)%4],0);
  for(let t=0;t<3;t++)add(C,52+9*a+3*j+t,S[(k+j+1+t)%4],F(k,t)^(F(k,F(t,t))<<2));
 }
}
if(G.reduce((a,b)=>a+b.length,0)/2!==19968)throw Error("cost");
for(let v=0;v<N;v++){
 const low=v<512;const c=G[v].map(w=>((v^w)>>4)&7);
 if(c.length!==(low?3:4)||new Set(c).size!==c.length||c.includes(0)||Boolean(c.reduce((x,y)=>x^y,0))!==low)throw Error("star");
 let p2=new Set(),p3=new Set();
 for(const a of G[v])for(const b of G[a])if(b!==v){
  if(p2.has(b))throw Error("four cycle");p2.add(b);
  for(const c of G[b])if(c!==a){if(p3.has(c))throw Error("six cycle");p3.add(c);}
 }
 if(low){
  let t=new Set([v]),front=[v];for(let j=0;j<5;j++){const next=[];for(const u of front)for(const w of G[u])if(!t.has(w)){if(w<512)throw Error("low distance");t.add(w);next.push(w);}front=next;}
 }
}

```
