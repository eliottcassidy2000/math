# Collatz 27 on odd Moore cycles and elliptic multiplication tables

December 12, 2026. Three exact links distinguish the seed, the modulus and the graph. With the 41 actual odd-step valuations of the integer seed 27 as weights, the best single degree-two target cycle preserves **27 of the 41** modular clock transports. The union of the three different target cycles is exactly K(3,3,3). And two curves over F₁₉, both with 27 points, realize different multiplication-by-3 collapse ladders.

These are finite, marked constructions. They do not explain long stopping times in general or prove a Collatz convergence statement.

## 1. The marked odd clock is a three-sheeted degree-two Moore cover

For a prescribed positive valuation e, the odd Collatz operation on its legal dyadic class is F_e(x)=(3x+1)/2^e. Its independently defined modular affine read on Z/27 is the same formula, interpreting division as multiplication by a unit. As [the odd-center 27 archive](https://github.com/eliottcassidy2000/math/blob/main/05-knowledge/results/chanpak_odd_center27_20261118/README.md) notes, its image is one coset of 3·Z/27. Use 2^(−e) as the marked origin of that coset. In target coordinates z=(F_e(x)−2^(−e))/3 mod 9 the map is exactly
```text
z = 2^(−e) x mod 9.
```

Put the ordinary step-one cycle C₂₇ on the domain. For an edge x→x+1 the target increment is 2^(−e) mod 9. The three unoriented target steps are the pairs ±1, ±4, ±2, for e=0,1,2 mod 3 respectively. Every target step is a unit, so its graph is a 9-cycle. The map is a three-sheeted graph covering onto that cycle. These cycles are degree-two Moore graphs in the all-diameter sense: C₂₇ has diameter 13 and order 1+2·13, while C₉ has diameter 4 and order 1+2·4. This is not the diameter-two Moore family, whose degree-two member is C₅.

Only e divisible by 3 preserves the ordinary step-one target adjacency. There is no unmarked single fixed degree-two target model for all valuations. The three transported C₉ graphs partition the edges of K(3,3,3) using the residues modulo 3 as parts: differences in the union are exactly the units modulo 9. This is literally the abstract graph of one ternary relation plane in the [frozen-seam work](ramanujan_erdos151_clean_plane_signed_ternary_transfer_20261212.md), with a particular Hamilton decomposition, not a claim that their red/blue constraints or dynamics coincide.

More generally on Z/3^d, d≥2, the output runs over a marked coset of size 3^(d−1). Since 2 has order 2·3^(d−2) modulo 3^(d−1), there are 3^(d−2) distinct unoriented target cycles, with edge-disjoint union K(3^(d−2),3^(d−2),3^(d−2)). The order formula follows inductively by cubing from v₃(2²−1)=1. Preservation of step-one adjacency holds exactly for e divisible by 3^(d−2). Successive prescribed odd maps compress the residue information by one ternary digit each, independently of how large the original integer gets; three such maps at modulus 27 yield a single residue.

## 2. A sharp approximation for the actual orbit of 27

The three clocks in the [archived 27-return report](https://github.com/eliottcassidy2000/math/blob/main/05-knowledge/results/session53_g27_collatz_cooper_20261024/collatz27-return/REPORT.md) are separate. Starting at 27, the 41 exact odd steps use 70 division steps, hence 111 ordinary steps in total; the actual ordinary peak is 9,232. First descent is to 23 after 37 odd steps and 59 divisions, or 96 ordinary steps. The first three valuations are (1,2,1), so they already use two different C₉ transports, even though after the third odd step the modular output forgets its input.

The full trajectory's valuation histogram modulo 6, in order 0…5, is
```text
(0,24,10,3,3,1).
```
Thus the three unordered cycle weights are (3,27,11); on the first-descent prefix they are (3,24,10). Each e is used here to weight a **whole marked modular graph map**, not as a claim of 27 graph visits along the integer trajectory.

The best fixed C₉ keeps 27 of the 41 clocks. More strongly, even a non-circulant degree-two target graph on the nine named vertices cannot do better on average over all source edges. Each candidate graph has nine edges and the three possible cycle edge sets are disjoint, so every retained edge is worth at most the largest class weight. Equality forces the entire winning cycle with step ±4. If instead the target is a tournament, choose the majority arrow separately on each of the 27 cross-part edges; the two opposite directed weights in each of the three classes give total optimum max(0,3)+max(24,3)+max(10,1)=37. This is the achievable average over source arcs, with each of those 37 clocks preserved in full under the majority orientation.

The binary matrices make the boundary visible. Let M_e have rows indexed by C₂₇, columns by the nine target labels, and one 1 per row at its image. Then the adjacency matrices obey
```text
A(C27) M_e = M_e A(C9 of step ±2^(−e)),   M_e^T M_e = 3I.
```
The left identity holds because each source vertex's two neighbors project to the two target neighbors. Across the three cycle choices the union adjacency matrix has the two off-diagonal J₃ blocks per row and no within-part edges. This is a binary incidence identity tied to marked arcs and not an identification of all tournaments with this matrix.

## 3. What an elliptic multiplication table really preserves

Over F₁₉, E:y²=x³+2x+1 has 27 points and P=(4,4) has order 27. Identify x mod 27 with [x]P. The exact odd affine clock then becomes
```text
X ↦ [2]^(−e) ([3]X + P).
```
The inverse power of [2] exists on this odd-order group. The degree-two edges X↔X±P are precisely the marked C₂₇. The successive images of [3] have sizes 27,9,3,1. Translation and unit multiplication move the coset and select a step without changing the fiber sizes.

But E':y²=x³+5 over the same F₁₉ also has 27 points and has group Z/9 × Z/3, checked by its [3]-image of size 3 and [9]-image of size 1. Its ladder is 27,3,1 despite having the same Frobenius trace −7. Finally the additive group of Paley(27) is (Z/3)³ and is killed by [3] in one step. These three group laws, not the shared population, govern the collapse. The chosen cyclic elliptic group gives a genuine transport of the integer residue clock, while the Paley additive group does not.

There is a separate planar obstruction from the [Pythagorean projection archive](https://github.com/eliottcassidy2000/math/blob/main/05-knowledge/results/pythagorean_27_recurrence_crossover_brouwer_moore_transport_20261209.md). A rational unit displacement has odd reduced common denominator (a denominator divisible by two would force both numerators even modulo four); the two numerators have opposite parity. On each coset of rational coordinates with odd denominators, coordinate-sum parity therefore two-colors every rational unit edge. No rational Pythagorean unit-distance drawing can close even one of the odd cycle steps C₂₇, C₉ or C₃ as a whole cycle. The abstract graph coverings remain valid; they do not turn into exact rational unit-distance realizations.

## Replay

Node.js: checks the finite trajectory, both elliptic groups, and 486 residue/elliptic intertwining cases.
```js

const mod=(x,q)=>(x%q+q)%q;
const inv=(x,q)=>{for(let k=1;k<q;k++)if(mod(x*k,q)===1)return k;throw Error("not a unit");};
const p=19;
function curve(a,b){
 const G=[null];for(let x=0;x<p;x++)for(let y=0;y<p;y++)if(!mod(y*y-x*x*x-a*x-b,p))G.push([x,y]);
 if(!mod(4*a**3+27*b*b,p)||G.length!==27)throw Error("curve");
 const add=(u,v)=>{if(!u)return v;if(!v)return u;const [x,y]=u,[z,w]=v;
  if(x===z&&!mod(y+w,p))return null;
  let s=x===z?mod((3*x*x+a)*inv(2*y,p),p):mod((w-y)*inv(z-x,p),p);
  let X=mod(s*s-x-z,p);return [X,mod(s*(x-X)-y,p)];};
 const mul=(n,P)=>{let Q=null;for(let j=0;j<n;j++)Q=add(Q,P);return Q;};
 const im=G, counts=[im.length];let S=im;
 for(let j=1;j<=3;j++) {S=[...new Map(S.map(P=>{let Q=mul(3,P);return [JSON.stringify(Q),Q];})).values()];counts.push(S.length);}
 return {G,counts,add,mul};
}
const E=curve(2,1),F=curve(0,5),P=[4,4],same=(u,v)=>JSON.stringify(u)===JSON.stringify(v);
if(E.counts.join()!=="27,9,3,1"||F.counts.join()!=="27,3,1,1"||E.mul(27,P)||!E.mul(9,P))throw Error("group ladder");
const step=[1,5,7,8,4,2],n=Array(6).fill(0);let x=27,H=0,S=0,C=0,glide,peak=27;
while(x!==1){
 let k=0,y=3*x+1;peak=Math.max(peak,y);
 while(y%2===0){y/=2;k++;}
 n[k%6]++;C+=k+1;S+=k;H++;
 if(y<27&&!glide)glide=[H,S,C,y];
 x=y;
}
if(n.join()!=="0,24,10,3,3,1"||H!==41||S!==70||C!==111||peak!==9232||glide.join()!=="37,59,96,23")throw Error("trajectory");
let checks=0;
for(let e=0;e<18;e++)for(let x=0;x<27;x++){
 let w=inv(mod(2**e,27),27),U=(mod(w*(3*x+1)-w,27))/3;
 if(U!==mod(w*x,9)||mod(w*(x+1),9)!==mod(U+step[e%6],9))throw Error("cycle projection");
 const V=E.mul(mod(w*(3*x+1),27),P);
 const adj=E.mul(w,E.add(E.mul(3,E.mul(x,P)),P));
 if(!same(V,adj))throw Error("elliptic clock");
 checks++;
}
console.log(n,E.counts,F.counts,glide,checks);
```
