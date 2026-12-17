# A marked triangle hypergraph can retain the integral overlap that a tournament forgets

**Working definition test, not an absolute-shtuka construction.** The early [metagraph and hypergraph purity work](https://github.com/eliottcassidy2000/math/commit/ca38e476380f790c585c83a55550197cb7168705) and [the directed-triangle design of doubly regular tournaments](https://github.com/eliottcassidy2000/math/commit/25499c447d4414779c8a55daf07b85430b903eae) give complementary shadows: which triangles can occur, and which local ports they meet. Neither retains the integral relation lattice of a marked comparison. The older [signed wiring and port holonomy](https://github.com/eliottcassidy2000/math/commit/b37963747f8b897719b742ec5bcf539d317c0311) suggests retaining the chain maps instead. The [absolute reconstruction ledger](https://github.com/eliottcassidy2000/math/blob/main/05-knowledge/results/absolute_reconstruction_20261209/README.md) already distinguishes this marked comparison from the global metric estimate.

Here are two finite exact tests of that distinction.

## Same pair skeleton and rational ranks; one missing bit

Let the original six vertices be ∞ and i∈Z/5. In both complexes keep every one of the 15 edges. Compare these two ten-face banks:

- Fan: every triangle containing ∞. This is the cone on the complete graph on the other five vertices.
- Twisted bank: for each i, the triangles {∞,i,i+1} and {i,i+1,i+3}.

Contract the same five ∞-edges as tree. The cycle space has ten integral chord coordinates. In the fan the ten triangle rows are those ten unit coordinates. In the twisted bank the first five faces kill the pentagon sides. Give each remaining directed diagonal i→i+2 a coordinate x_i. The other five relations are x_(i+1)+x_(i+3)=0, i∈Z/5. They identify a sign-alternating circuit along step 2 of the pentagon. After the loop it returns with the opposite sign, imposing exactly 2x=0 and no smaller relation. The two integer quotients are respectively zero and Z/2, though both have rational boundary rank ten and the same unmarked pair skeleton and face count. The torsion cannot be inferred from the equality of rational ranks or the number of faces.

The overlap can also be witnessed in its *lift direction*. Transpose conventions if desired; put one integral relation per equation in a two-term finite comparison map. Over Z/2 the twisted bank has one extra kernel bit with all diagonals set to one. It does not lift to an integral kernel element, or even to a kernel element mod 4 reducing to that bit: an alternating odd loop would force an odd coordinate to equal its negative mod 4. The fan has no such bit.

## Both are marked banks inside one actual tournament

For any finite simplicial 2-complex, barycentrically subdivide: the three vertex layers are original vertices, edges and faces. Orient every cross-layer arc 0→1→2→0; within a layer use any fixed linear order. Every full flag vertex⊂edge⊂face is now a directed triangle of the tournament. Mark exactly those triangles, and the pair incidences of the subdivision. Thus a finite 2-dimensional overlap complex can be carried without losing its integral topology. In the two examples there are 6,15,10 labels on the three layers; independently name the ten face labels. This is the **same** ambient 31-vertex tournament, while its selected triangle banks have different torsion. Even if every ambient edge is kept, the only added effect is a free H₁ summand: attach missing edges as extra one-cells to the connected subdivisions and attach no extra two-faces. Do not fill all tournament cycles: that would add unapproved comparison relations.

## Candidate local data and a source-level negative control

Use a hypergraph of named simultaneous comparisons, with an integral coefficient module on each incidence and restriction/composition maps; derive the overlap complex before tensoring with a field. For a two-term free comparison C⁰→C¹ over a DVR with uniformizer π, reduction gives the exact sequence

    0 → ker(d)/π^k ker(d) → ker(d mod π^k) → (coker d)[π^k] → 0.

To see the boundary explicitly, lift a modular solution a, divide d(a) by π^k in the free target, and take its cokernel class. The result is independent of the lift up to image; it vanishes exactly when a correction by π^k produces an integral solution. Conversely a π^k-torsion class supplies such a lift from its annihilation equation. This is the local invariant that the toy tournament example tests. In a shtuka candidate the next obligations are actual Frobenius maps on these complexes, the arrows where restriction and Frobenius commute, and a simultaneous section estimate; the incidence pattern alone does not supply any of them.

The [linked Zhang proof guide](https://github.com/kzoacn/math/blob/main/preprints/Elliptic-Curve-Discrete-Logarithms-in-L-half-Time-December-16-2026/proof-guide.md) describes a separate, concrete phenomenon: choose consistent lifts and interpolate before dividing coefficients; many individual node values in the reported finite test cannot be divided first. The overlap analogy is to retain which observations participate in one comparison before testing divisibility. It does not identify this preprint with Levent’s definition, verify the algorithm, or imply the advertised number-theory conclusions. The statements-only source, as documented in the reconstruction ledger, does not itself define the common arithmetic object.

## Exact local replay (Node.js)

```js
const p=new Map();
const mod=(x,n)=>(x%n+n)%n;
for(let i=0;i<5;i++){const j=(i+2)%5;p.set(i+','+j,[i,1]);p.set(j+','+i,[i,-1]);}
const A=[];
for(let i=0;i<5;i++){
 const t=[i,(i+1)%5,(i+3)%5],r=Array(5).fill(0);
 for(let j=0;j<3;j++){const x=p.get(t[j]+','+t[(j+1)%3]);if(x)r[x[0]]+=x[1];}
 A.push(r);
}
for(const m of [2,3,4,8,9,16]){
 let s=0,odd=0;for(let u=0;u<m**5;u++){
  const x=Array.from({length:5},(_,i)=>Math.floor(u/m**i)%m);
  if(A.every(r=>mod(r.reduce((a,y,i)=>a+y*x[i],0),m)===0)){s++;if(x[0]%2)odd++;}
 }
 if(s!==(m%2?1:2)||odd!==(m===2?1:0))throw Error([m,s,odd]);
}
```
