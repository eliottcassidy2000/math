# From the golden Möbius band to the seven-site torus

This note connects the [golden trace quintic](https://github.com/eliottcassidy2000/math/blob/b90d2b12c82379b7b612c1eabcc82c15a3d53a89/05-knowledge/results/golden_quintic_recursive_colors_20261203/QUINTIC.md), the [Alexander face-placement witness](https://github.com/eliottcassidy2000/math/commit/b8738ed632a9217281d9e477db7b779f75265ef4), and the [prime/sevenfold lanes](https://github.com/eliottcassidy2000/math/blob/d3029a28b767d0f0f60575e1d0b1597966b8e977/01-canon/theorems/THM-4094-hamiltonian-matching-deficit-and-two-prime-lane-completeness.md). The common mechanism is that a quotient can retain one layer while erasing the incidence or action needed at the next. These are not equivalent barriers or a solution of Chan–Pak.

## The consecutive-window flag is a disk bundle

On Z/(2k+1) orient i→i+d for 1≤d≤k. The maximal transitive faces are exactly the consecutive windows {i,i+1,…,i+k}. Every transitive subset has a source i and therefore lies in its outgoing window; each full window is itself transitive.

Cut the cyclic sequence of top-dimensional simplices into a chain before identifying repeated end labels. The chain of consecutive k-simplices on the linear list 0,…,3k is a stacked ball: each simplex is attached along the immediately preceding last facet and introduces one new vertex. The first facet [0,…,k−1] and last facet [2k+1,…,3k] are disjoint boundary disks. Identify them by the shown order. All vertices identified in passing to the tournament flag are on these facets, and faces repeated across the cut are precisely their subfaces. This is the usual stacked-ball gluing construction of a disk bundle over a circle, with fiber D^(k−1); compare [the corresponding stacked-boundary sphere-bundle construction](https://repository.ias.ac.in/1005/).

In the increasing order on the chain, orientations of adjacent simplices differ by a factor (−1)^(k+1). There are 2k+1 simplices, so the first and last signs are equal. In the increasing order on the two facets, the induced boundary signs are (−1)^k and +1. The gluing is orientable exactly for odd k. In particular k=2 gives a Möbius band and k=3 a solid torus. The torus boundary has seven vertices, fourteen faces, and every one of its twenty-one edges.

## The golden field fixes the flag but not the arrows

For the archived solvable quintic X^5−5X^3+5X−3, the Galois group on five root addresses is C5⋊C4, and the multiplier 2 acts on the two orientation signs by (s,t)→(−t,s), as in [the determinant-sign note](https://github.com/eliottcassidy2000/math/blob/d3029a28b767d0f0f60575e1d0b1597966b8e977/05-knowledge/results/quintic_det_stress_sign_circuit_20261203/README.md). The four circulant tournaments form one multiplier orbit; each has H=15 and the abstract Möbius flag. The two distinct **labelled** flags are obtained by identifying each tournament with its converse. Their boundary cycles have step ±2 or ±1, respectively: for the {1,2} tournament the step ±2 edges occur in one triangle each, while the step ±1 edges occur twice. Multiplier 2 exchanges those boundary cycles. Consequently the stabilizer of either labelled flag is exactly C5⋊{±1}; its fixed field is Q(√5), the discriminant field. The single directed tournament has smaller stabilizer C5 and descends only to Q(ζ5) within the splitting field. Thus the quadratic step retains the incidence geometry without choosing the arrows.

This is not the earlier five-vertex sphere: its bipyramid distinguishes a two-element pole set from a three-element equator, so it cannot be invariant under the transitive five-cycle on the roots. The 4→5 radical threshold is separate as well: S4 is solvable, while the generic quintic has S5 and its nonsolvable A5; our golden example is solvable by radicals because its action is the smaller affine group. No tournament can have A5 as an automorphism group: a nontrivial involution would transpose some pair of vertices and reverse its arc. The link here is the precise action on labelled faces and its fixed field, not a claim that wildness causes radical failure.

## Eight seven-site choices, two topologies, one permitted symmetric lane

A named seven-cycle has three antipodal difference pairs and exactly eight invariant orientations. Multipliers give an orbit of six, represented by C(1,2,3), and an orbit of two, represented by Paley C(1,2,4). This is an exact count in the cyclic chart, not a universal optimality assertion about arbitrary relabelings. The former flag is the stacked solid torus above; the latter has 7 vertices, 21 edges, 21 triangles and no higher faces. In the Paley flag contract the star at 0 as a spanning tree in the fundamental-group presentation. The nine triangles at 0 kill nine generators. Then triangles 125,135,145,146,234,236 successively kill the remaining edges 15,13,45,46,23,26. Thus the flag is simply connected, and Euler characteristic 7 gives H₂=Z⁶. Choosing spherical representatives and applying the simply connected homology version of Whitehead gives homotopy type a wedge of six 2-spheres.

The [septic profile proof](https://github.com/eliottcassidy2000/math/blob/6db6e19e365d3feb754ef9bc7c49cea99cfb44fa/05-knowledge/results/septic_double_prime_seams_20261203/TOURNAMENTS.md) gives H=175 and 189. More importantly all higher ordered path-cover coordinates agree. So the same seven-bit comparison bank hides a solid-torus-to-sphere-wedge change even while it retains all the multi-run coordinates. For the symmetric 7p lane, if a seven-cycle moves just one orbit then that orbit is a module. The Paley module's order-three multiplier extends by the identity elsewhere. Every automorphism acts freely on ordered Hamiltonian paths, so a 7p target with p≠3 cannot use the Paley module. This leaves the solid-torus type in that marked single-orbit regime. No restriction on rigid 7p witnesses follows. The verified first two primes of the order-seven symmetric lane remain 593 and 827, not a proof for all p.

The earlier [golden 55/105 reset](https://github.com/eliottcassidy2000/math/blob/d3029a28b767d0f0f60575e1d0b1597966b8e977/05-knowledge/results/chanpak_55_105_golden_20261110/README.md) gives the concrete next test: retaining a scalar height, a core, or a multiplicative phase does not automatically retain a common source. Test whether admissible resets preserve the new face topology while preserving named port data. The box of eight signs does not itself produce a 7p realizer.

## Replay

Enumerate all four and eight sign choices, group by multiplier orbits, and verify the displayed f-vectors, F₂ Betti numbers and Hamilton counts (Node).

```js
function rank(L) {const d=new Map(); for(let z of L)while(z){let i=z.toString(2).length-1;if(d.has(i))z^=d.get(i);else{d.set(i,z);break;}} return d.size;}
function stats(p,S) {
 const A=Array.from({length:p},(_,i)=>Array.from({length:p},(_,j)=>S.includes((j-i+p)%p)));
 const F=Array.from({length:p},()=>[]);
 for(let m=1;m<1<<p;m++){const I=Array.from({length:p},(_,i)=>i).filter(i=>m>>i&1);
  if(new Set(I.map(i=>I.filter(j=>A[i][j]).length)).size===I.length) F[I.length-1].push(m);
 }
 const B=[0,...F.slice(1).map((f,k)=>rank(f.map(m=>F[k].reduce((z,s,i)=>(s&m)===s?z|(1n<<BigInt(i)):z,0n)))),0];
 const f=F.map(x=>x.length),b=f.map((x,i)=>x-B[i]-B[i+1]);
 let boundary=[];
 for(const e of F[1])if(F[2].filter(t=>(t&e)===e).length===1)boundary.push(Array.from({length:p},(_,i)=>i).filter(i=>e>>i&1));
 const D=Array.from({length:1<<p},()=>Array(p).fill(0));
 for(let i=0;i<p;i++)D[1<<i][i]=1;
 for(let s=1;s<1<<p;s++)for(let i=0;i<p;i++)if(D[s][i])for(let j=0;j<p;j++)if(!(s>>j&1)&&A[i][j])D[s|(1<<j)][j]+=D[s][i];
 return {S,f,b,boundary,H:D[(1<<p)-1].reduce((a,b)=>a+b,0)};
}
const normalize=(p,S)=>S.map(x=>(x+p)%p).sort((a,b)=>a-b).join(",");
for(let p of [5,7]){
 const r=(p-1)/2,Z=new Map();
 for(let m=0;m<1<<r;m++){
  const S=Array.from({length:r},(_,i)=>m>>i&1?p-1-i:i+1);
  const O=new Set(Array.from({length:p-1},(_,i)=>normalize(p,S.map(x=>x*(i+1)%p))));
  const K=[...O].sort()[0];
  if(!Z.has(K))Z.set(K,{orbit:O.size,...stats(p,S)});
 }
 console.log(p,[...Z.values()]);
}
```
