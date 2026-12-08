# Six phases and one fixed address: Hadwiger–Nelson on marked tournament cards

## 1. What actually differs after six steps

In the [Snaky/Cayley lift](../snaky_nonbacktracking_collatz_lift_20261208/README.md), all-even and all-odd each trace a geometrically closed hexagon. For the shortcut branches E(x)=x/2 and O(x)=(3x+1)/2, the latter acts on x+1 by multiplication by 3/2. Modulo 19,

    E^6(x) = 11x,       O^6(x) = x.

The first is one fixed address and six triples; the second fixes every address. These are branch-word actions on the odd address, not claims that all addresses admit either word on the integers without the binary legality register.

Let R=Z[rho] with rho=exp(pi i/3). Reduction rho→8 mod19 gives a quotient with norm-19 kernel (3+2rho). The six unit directions are U=<8>={1,8,7,18,11,12}. Thus E^6 is genuine rotation by rho^4 on the quotient of the triangular lattice of hexagon centers; O^6 has no rotation. It takes three even laps, but only one odd lap, to act trivially on the whole address chart. Modulo the norm-seven ideal with rho→3 the same directions give all six nonzero residues: the quotient graph is K7. [Prior work on the norm-seven torus and the physically planar seven-image cube](../hadwiger_six_seven_eight_20261025/SYNTHESIS.md) distinguishes these two objects.

## 2. A 6-or-7 gap on the SAME mod-19 graph

Let G19 join x,y when y-x is in U. Regard the six phase labels as C2×C3, or the six nonconstant three-bit words. Use rho for a six-cycle on those labels. Its fourth power rotates the two sign triples separately, the even return; the odd return acts as identity.

**Phase-locked theorem.** The center-deleted G19 has a proper coloring with a free six-phase palette. The full G19 does not admit any coloring with that prescribed palette action, because its center is fixed while all six labels move. One extra fixed color suffices. This also holds with just the required even return, if its palette action is prescribed to be two 3-cycles.

Proof of sufficiency: the three nonzero rho-orbits are a·8^j with a=1,2,4. Assign phase j+s_a modulo 6, with (s_1,s_2,s_4)=(0,1,1), and give 0 the extra color. Within an orbit no different addresses share a color. For two different orbit representatives a,b put T_ab={k : b·8^k−a in U}. In the order (1,2),(1,4),(2,4) these sets are {0},{1,2},{1,2,5}. A same-color contact occurs exactly when s_a−s_b lies in T_ab. Here the differences are 5,5,0; each avoids its forbidden set. There are nine offset patterns modulo common phase rotation.

**The prescribed action is essential.** Without locking the phase G19 needs just five colors. In residue order 0,…,18 one proper coloring is
    3,0,1,2,0,2,1,2,4,2,3,1,4,3,0,3,1,0,4.
It is even-return equivariant if one allows a single 3-cycle and two fixed colors. The independence polynomial is 1+19z+114z²+247z³+152z⁴, ruling out four colors. In particular the 7 here is a **relative interface requirement**, not the chromatic number of the quotient. It measures what it costs to preserve the two signed triples through gluing.

## 3. Which contacts are manufactured by a quotient?

The radius-two hexagon B in R is a transversal of the norm-19 quotient. Its 19 lattice points give 42 actual unit edges and 15 extra quotient edges. For instance axial points (-2,0) and (0,2) differ by 2+2rho of squared length 12, but the quotient reads its residue as -1. Thus marking only the residue of the edge loses a winding bit exactly where a physical proof needs it. The earlier [geometric Collatz representation](../session140_collatz_hexagonal_geometry_20261102/hadwiger_nelson/README.md) retains actual displacements; the [Moore/Hadwiger contact comparison](../moore57_quadratic_tensors_20261125/HADWIGER-NELSON-PHYSICAL-SLOTS.md) similarly distinguishes actual jointly legal contacts from projected shadows.

**No alternative planar placement rescues the full quotient.** If G19 had an injective unit-distance realization, pull it back to the triangular lattice. The four vertices of any two adjacent elementary triangles have distinct residue labels by the radius-two injection. Once the image of one triangle is fixed, the adjacent triangle's third vertex must occupy the other intersection of the two unit circles; it cannot coincide with the previous triangle's third vertex. Propagate through the connected dual graph of the lattice triangles. The entire pullback must be a single Euclidean isometry, contradicting periodicity by the nonzero kernel vector 3+2rho. Thus even changing every coordinate cannot realize all 57 contacts of G19 in the plane.

Exact finite seam census: with the 42 physical edges held fixed, one of nine seams suffices to obstruct three colors; the other six seams can all be imposed without changing the three-colorability. At four colors at least nine seams are necessary to obstruct coloring; exactly nine distinct 9-seam sets do it. Twelve compatible seams can still be imposed, but no thirteen. This separates how many contacts one takes from which contacts one takes.

## 4. An exact tournament form of the unrestricted bit

Take any ordered finite set of distinct physical points P. Hold each contact arc u→v forward in the point order exactly when the distance is one; orient the remaining point pairs backward. Add three named reference vertices a_1,a_2,a_3. Each point's outgoing-reference comparisons (use bits 1 for a_j→v) supply one word in {0,1}³. These comparison bits can all be placed in free chords: insert a fresh spacer between consecutive marked vertices in a prescribed Hamiltonian order, then keep the spine and the point-pair signs fixed. The only variables are the three reference comparisons per point.

Six colors are the three-bit words other than 000 and 111: each is a minority coordinate and a majority sign. Seven colors restore 000, keeping 111 forbidden. At each physical contact u<v, the three directed triangles (a_j,u,v) measure the edge response. In signed notation s is skew with entries ±1, and the oriented product is

    s(a_j,u) s(u,v) s(v,a_j) = -s(u,v) s(a_j,u) s(a_j,v).

All three match the baseline -s(u,v) exactly when the endpoints have the same word. Thus a forbidden contact is a local five-mark condition in one ordinary Hamiltonian-spine tournament. If one wants a nonnegative harmonic check, the same equality indicator is 1/8 times the sum of the eight Walsh characters of the bitwise difference. Taking its sum over physical contacts is exact: zero precisely for an admissible tiling. No global common orientation of unrelated point clouds is needed; a finite test preserves its actual sites and reference marks.

By de Bruijn–Erdős compactness, equivalently test a growing enumeration of point sets in the countable plane of real-algebraic coordinates. Indeed any finite real unit-distance graph has a realization there by real-closed-field transfer: write the squared-distance equalities, nonedge inequalities, and distinctness conditions. Consequently, given [the lower bound of six and upper bound of seven](https://github.com/openai/math/blob/main/preprints/The-Euclidean-plane-is-not-five-colorable-September-23-2026/build/sections/introduction.tex), the decision is literally whether the seventh-word switch must be opened for **some physically realized finite board**.

The mod-19 example is a template, not a plane obstruction. For a proof of seven using it, the needed attachment must transmit the two phase triples by actual unit-distance constraints, not impose equivariance by hand or glue the 15 quotient seams as if they were physical. Equivalently, on a finite board with a six-terminal rim known to use six different colors, a seventh is forced if its boundary-extension data forbid the center from taking all six rim labels. An actual unit hub with a ring of six does not do that by itself: its rim can repeat colors. The search target is to lock the rim by attachments, keeping exact coordinates and the full extension relation through composition.

## Exact replay of the finite graph and seams (JavaScript)

```js
const M=x=>((x%19)+19)%19, U=[1,8,7,18,11,12];
const check=x=>{if(!x)throw Error("failed")};
const V=[],R=[],S=[],N=Array.from({length:19},()=>[]);
for(let a=-2;a<=2;a++)for(let b=-2;b<=2;b++)
  if(Math.max(Math.abs(a),Math.abs(b),Math.abs(a+b))<=2)V.push([a,b]);
check(new Set(V.map(([a,b])=>M(a+8*b))).size===19);
for(let i=0;i<19;i++)for(let j=i+1;j<19;j++){
  let a=V[j][0]-V[i][0],b=V[j][1]-V[i][1];
  if(!U.includes(M(a+8*b)))continue;
  if(a*a+a*b+b*b===1){R.push([i,j]);N[i].push(j);N[j].push(i)}
  else S.push([i,j]);
}
check(R.length===42&&S.length===15);
let all=[...R,...S], forbid=Array(19).fill(0), hist=Array(6).fill(0);
for(let [i,j] of all){forbid[i]|=1<<j;forbid[j]|=1<<i}
function independent(i,mask,k){if(i===19){hist[k]++;return}
  independent(i+1,mask,k);if(!(forbid[i]&mask))independent(i+1,mask|(1<<i),k+1)}
independent(0,0,0);
check(hist.join()==="1,19,114,247,152,0");
let fg=[3,0,1,2,0,2,1,2,4,2,3,1,4,3,0,3,1,0,4];
let fs=(a,b)=>M(a+8*b);
check(all.every(([i,j])=>fg[fs(...V[i])]!==fg[fs(...V[j])]));
for(let k of [3,4]){
  let colors=Array(19).fill(-1),ok=new Uint8Array(1<<15),total=0;
  function paint(n,max){
    if(n===19){let a=0;S.forEach(([i,j],b)=>{if(colors[i]===colors[j])a|=1<<b});
      ok[a]=1;total++;return}
    let r=-1,i=-1;
    for(let j=0;j<19;j++)if(colors[j]<0){let t=20*new Set(N[j].map(u=>colors[u]).filter(v=>v>=0)).size+N[j].length;
      if(t>r){r=t;i=j}}
    for(let c=0;c<Math.min(k,max+2);c++)if(!N[i].some(j=>colors[j]===c)){
      colors[i]=c;paint(n+1,Math.max(max,c));colors[i]=-1}
  }
  paint(0,-1);
  let patterns=ok.reduce((a,b)=>a+b,0);
  for(let b=0;b<15;b++)for(let a=0;a<ok.length;a++)if(a&(1<<b))ok[a]|=ok[a^(1<<b)];
  let min=16,num=0,max=-1;
  for(let a=0;a<ok.length;a++){
    let h=a.toString(2).replace(/0/g,"").length;
    if(ok[32767^a])max=Math.max(max,h);
    else{if(h<min){min=h;num=0}if(h===min)num++}
  }
  check([total,patterns,min,num,max].join()===(k===3?"1,1,1,9,6":"5318,777,9,9,12"));
}
let conflicts=(a,b)=>U.flatMap((z,j)=>U.includes(M(b*z-a))?[j]:[]);
check([conflicts(1,2),conflicts(1,4),conflicts(2,4)].map(x=>x.join()).join(";")==="0;1,2;1,2,5");
let offsets=0;
for(let d=0;d<6;d++)for(let e=0;e<6;e++)
  if(!conflicts(1,2).includes((6-d)%6)&&!conflicts(1,4).includes((6-e)%6)&&!conflicts(2,4).includes((d-e+6)%6))offsets++;
check(offsets===9);
check(11**3%19===1 && 64*11%19===1 && (3**6-2**6)%19===0);
```
