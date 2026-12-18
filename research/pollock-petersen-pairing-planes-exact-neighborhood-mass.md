# How much of Pollock's marked cubic survives near the Petersen pairing planes?

The five-term tetrahedral conjecture is not solved here. In the archived [complementary-divisor chart](https://github.com/eliottcassidy2000/math/blob/main/05-knowledge/results/kaczynski_pollock_balanced_diameter_quotient_sparsity_13_over_30_20261211.md), the virtual offsets satisfy sum r_i=−1 and meet the zero locus of G=(1+Σr_i³)/3. Append x₆=1. Pairing the six named positions into opposite pairs gives 15 affine planes lying on G=0. The [marked Segre local count](https://github.com/eliottcassidy2000/math/blob/main/05-knowledge/results/gauss_pollock_virtual_segre_local_density_marked_petersen_20261211.md) recovers the Petersen graph on the ten sign nodes by retaining the partner of 6. We can now measure **exactly** how much of the local cubic lies close to the pairing planes, with no hypothesis about how residues distribute among physical integer targets.

For p odd, call a solution of G=0 modulo p^k *j-close* if it belongs modulo p^j to at least one of the 15 literal planes, where 1≤j≤k. Write μ_j for the limit of the number of these solutions divided by p^{3k}. Then
```
p^(3j) μ_j =
 (15+60/p) p^(2j) − 95 p^j + 40 p^(j−1)
 −90(p−1)(j−1)p^(j−1) + 5.
```
In particular the near-plane mass decays like **(15+60/p)p^(-j)**. The total cubic mass is 1+5/p−(5|p)/p². The density of the cancellation planes at increasing precision is therefore zero even after singular-neighborhood corrections. A rule that always stays within p^j of an opposite-pair template cannot account for a fixed positive share of this local mass uniformly in depth.

## Degree two supplies the equations; degree three supplies the marked overlap

A pair of pairing planes gives an alternating degree-two union of two matchings. If the matchings share a pair, that union is a doubled edge plus a four-cycle: the intersection is a line with two sign nodes. If they share no pair, the union is a hexagon: the intersection is just a sign node. The line has two nodes; keeping the partner of 6 recovers the degree-three Petersen edges among the 45 node-to-node pairs. The other 30 pairs also have line intersections but have two possible partners of 6. Thus treating all lines as the Petersen edges, or treating their two-regular routing as the entire cubic, discards real information.

Here is the exact incidence count over a ring of odd cardinality q=p^j. Every node belongs to six planes. Among their 15 plane pairs, nine intersections are lines, one for every other node. Globally there are 45 lines. To see that no line belongs to three planes, either use the two-node calculation (any two sign nodes have exactly two common planes), or inspect the three matchings on the unmarked four positions. A triple with no common pair has two matchings sharing no pair, hence meets only at a node if at all. A triple with a common pair forces the remaining four coordinates to zero, since their three matchings contain a triangle and 2 is invertible. This leaves a point only when the common pair includes label 6. There are exactly five such smooth triple points. They lie on three of the intersection lines each.

Subtract the 90 incidences of nodes and the 15 incidences of smooth triple points from the 45q points on the lines. Counting the 15q² incidences with planes then gives:
```
number of marked planes through a point          1              2             3   6
number of points                             15(q−3)²       45q−105          5  10
```
Hence their union has U(q)=15q²−45q+45 points. Within a single node residue, the translated union at additional precision q' has size f(q')=6q'²−9q'+4, since six planes through the origin have nine pairwise line intersections and no other multiply covered point except the origin. Thus at level j, points differing from a specified node by exactly valuation e, 1≤e<j, number f(p^(j−e))−f(p^(j−e−1)).

## Physical lifts and the mass formula

A smooth plane point modulo p^j has p^{3(k−j)} lifts to the full cubic. A nonnode point in a node residue with valuation e<j has an actual integral lift on a plane. At that lift the gradient of G has minimum valuation e: the quadratic tangent cone is nondegenerate modulo p and the higher terms carry more powers of p. Translating by p^j and dividing the equation by p^{j+e} gives a unit derivative. Its level-k lift count is therefore p^[4(k−j)−max(0,k−j−e)]. At the node itself substitute r=node+p^j v. The equation divides by p^{2j}, leaving the split quadratic plus a p-divisible cubic; its normalized local count at depth h is 1+1/p−p^{−h−1} by the [node recurrence](https://github.com/eliottcassidy2000/math/blob/main/05-knowledge/results/gauss_pollock_virtual_segre_local_density_marked_petersen_20261211.md).

It follows that
```
p^(3j) μ_j =
 U(p^j) −10 f(p^(j−1))
 +10 Σ_{e=1}^{j−1} p^e [f(p^(j−e))−f(p^(j−e−1))]
 +10 p^j (1+1/p).
```
Telescoping and evaluating the geometric sum yields the displayed result, also at p=3 because the node proof uses the divided polynomial G. The dyadic layer is different: the ten sign nodes initially collide, so the odd-prime tube formula is not applied at 2.

The [Clebsch pairing atlas](https://github.com/eliottcassidy2000/math/blob/main/05-knowledge/results/pollock_zero_cube_clebsch_rational_lines_20261210.md) motivates distinguishing ordinary pair incidences from concurrence. The [physical Petersen cycles](https://github.com/eliottcassidy2000/math/blob/main/research/petersen_physical_cycles_pollock_ternary_and_rule90_loss_20261213.md) distinguish a named relation from an abstract 15-site register, and the [near-capacity Gilbreath common word](https://github.com/eliottcassidy2000/math/blob/8a5014cf29a58fe758923ffaa06010b5b5430fdb/research/gilbreath-hub-near-capacity-physical-word-gluing.md) cautions against converting a quotient count into an integer witness. Here the count is useful because it identifies the missing *transverse* directions that an honest five-term proof needs to handle.

## Exact replay

Count directly using G and the 15 matchings at small odd prime powers, and compare against the finite-k formula before taking the limit.

```js

function pairings(A){if(!A.length)return [[]];const e=A[0];return A.slice(1).flatMap(u=>pairings(A.filter(v=>v!==e&&v!==u)).map(M=>[[e,u],...M]));}
const M=pairings([0,1,2,3,4,5]), sqt=(a,b)=>a**BigInt(b), f=q=>6n*q*q-9n*q+4n, U=q=>15n*q*q-45n*q+45n;
function predicted(p,j,k){
 const P=BigInt(p),q=sqt(P,j);
 let S=(U(q)-10n*f(q/P))*sqt(P,3*(k-j));
 for(let e=1;e<j;e++)S+=10n*(f(sqt(P,j-e))-f(sqt(P,j-e-1)))*sqt(P,4*(k-j)-Math.max(0,k-j-e));
 if(k<=2*j)return S+10n*sqt(P,4*(k-j));
 const n=k-2*j;return S+10n*sqt(P,4*j)*(sqt(P,3*n)+sqt(P,3*n-1)-sqt(P,2*n-1));
}
function direct(p,k){
 const Q=p**k,R=Array(k).fill(0n);
 for(let a=0;a<Q;a++)for(let b=0;b<Q;b++)for(let c=0;c<Q;c++)for(let d=0;d<Q;d++){
  const e=-1-a-b-c-d, g=(1+a**3+b**3+c**3+d**3+e**3)/3;
  if(g%Q)continue;
  const x=[a,b,c,d,e,1];let v=1;for(let j=1;j<=k;j++){
   v*=p;
   if(M.some(P=>P.every(([s,t])=>(x[s]+x[t])%v===0)))R[j-1]++;
   else break;
  }
 }
 for(let j=1;j<=k;j++)if(R[j-1]!==predicted(p,j,k))throw Error([p,j,k,R[j-1],predicted(p,j,k)]);
 return R.map(String);
}
console.log([[3,3],[5,2],[7,2],[11,1]].map(([p,k])=>[p,k,direct(p,k)]));

```
