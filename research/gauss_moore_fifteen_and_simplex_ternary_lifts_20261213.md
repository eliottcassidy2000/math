# From Moore diameter to the physical fifteen, and from Lucas digits to simplex sums

Start with the [Petersen triality atlas](../05-knowledge/results/petersen_f4_triality_ogg_torsion_simple_group_alphabets_20261208.md), [curvature and duality](https://github.com/eliottcassidy2000/abstract-structures/tree/main/concepts/curvature-and-duality), [Pollock local densities](https://github.com/eliottcassidy2000/abstract-structures/tree/main/concepts/pollock-local-vs-global), and [Fermat/Bott clock](https://github.com/eliottcassidy2000/abstract-structures/tree/main/concepts/fermat-bott-clock). The transfers here concern different marked operations.

## 1. Exactly what the Moore graph forces in the physical fifteen

The marked fifteen are edges of Petersen P=KG(5,2). They have two structures: physical adjacency in L(P) means sharing a vertex of P, while the five three-element fibers are grouped by the omitted fifth letter. The scalar K6/5-torsion model reads the latter via the same A5 involutions, but an Ogg or Mazur partition is not an equivariant transport of physical adjacency. [Hardy's separate count](https://github.com/eliottcassidy2000/abstract-structures/commit/0f2a77a942b64e6cc2a34c7e598ae94cff7fb9b9) shows only five Singer steps are physical. Here is a structural derivation of why the *actual* physical graph nevertheless has 160 Hamilton cycles, without enumerating its 15! orders.

**Cubic line-graph lemma.** For a simple cubic graph with more than four vertices, Hamilton cycles of the line graph correspond to a vertex-simple cycle C in the original graph whose complement is independent, together with a choice of endpoint on C for each chord of C. Off-cycle edges to vertices outside C have a forced endpoint. On the line-graph cycle insert each extra edge between the two cycle edges at its assigned endpoint.

To invert, at a vertex of the cubic graph the three incident edge-marks form a triangle in its line graph. The Hamilton cycle uses zero, one or two of those triangle edges; three would close off a separate triangle. A mark with one incident used step at one endpoint has exactly one at the other. Thus these marked original edges form a union of cycles. At a vertex using one step they are the two incident marks of that step; at a vertex using two steps they are its two outer marks. The middle mark then receives zero steps at its other endpoint. Such a middle mark only subdivides the step at its assigned vertex, so it does not connect different cycles. The line-graph Hamilton cycle forces exactly one original cycle, and edges with both endpoints outside it would be uncovered. The construction and extraction are inverse, including modulo reversal.

For Petersen, two omitted vertices could not be adjacent (they would violate independence). If nonadjacent, the Moore diameter-two property makes them share a neighbor. That neighbor is on the cycle and would have two off-cycle edges, impossible in a cubic graph. So the dominating cycle omits at most one vertex. Petersen has no Hamilton cycle: write its outer pentagon and inner pentagram with five spokes. A spanning cycle uses an even nonzero number of spokes. With two, their endpoints would have to be adjacent in both pentagons, which have step sizes 1 and 2. With four, make the omitted spoke index 0. On both layers the four spoke endpoints get paired as {1,4} and {2,3}, one pair via vertex 0 and the other directly, so the result splits into two circuits. Thus each physical Hamilton cycle comes from a 9-cycle. Removing any one vertex leaves exactly two 9-cycles by the small replay below; the graph is vertex-transitive. Of the six edges outside a 9-cycle, three go to the omitted vertex and are forced, and three are chords with independent endpoint choices. This proves 10·2·2³=160 and explains the genuine three binary choices. Moreover the omitted vertex's star forms a triangle in the complement of every physical Hamilton cycle in L(P), so there cannot be a second edge-disjoint physical Hamilton cycle. The five scalar triangles are a different, disjoint edge structure.

The geometric 3→5 map of Schlӓfli types is a separate duality-respecting operation: (4,4)→(3,3), (3,6)→(3,4),(3,5), and (6,3)→(4,3),(5,3). It moves from zero to positive curvature, not by embedding the planar tiling or by changing the Moore degree. Conversely at tournament order four the converse involution has two fixed classes and one exchanged pair; retaining the named Hamilton path gives fibers 1,1,1,5. A fixed type or a small fiber alone does not transport an incidence relation.

## 2. A high-dimensional simplex digit law

Let B_d(x)=binom(x,d), with the usual d-simplex number T_d(n)=B_d(n+d−1). For any prime p, write d=p^k+b, 0≤b<p^k. Fix x≡b mod p^k. For h=p^(k+s)t and s≥0,
```
B_d(x+h)−B_d(x) ≡ p^s t (mod p^(s+1)).
```
In Vandermonde's expansion use binom(h,j)=(h/j)binom(h−1,j−1). All j in [1,d] other than p^k have v_p(j)<k and vanish modulo p^(s+1). The one surviving factor contributes p^s t by Lucas applied to h−1 at the lowest k digits. Its companion B_b(x) is 1 mod p by Lucas on the fixed lower address. This proves the displayed congruence and a unique next digit at each level. In particular all d in [p^k,2p^k−1] need only one summand locally at p. This extends [Shannon's tetrahedral digit observation](https://github.com/eliottcassidy2000/math/commit/c0cd9ade6b5c4e9394c11f23434ecfc3957f7716): at p=3 it covers dimensions 3,9,27,36 and whole blocks, not just pure powers.

**Exact summand counts for the six requested dimensions.** The uniform number of d-simplex summands needed to cover residues modulo every power of 3, with positive indices allowed, is:
```
dimension d:  2  3  6  18  27  36
summands:     3  1  3   2   1   1
```
For d=2,6,18 put d=2·3^k, and fix b mod 3^k. The polynomial F_b(t)=B_d(3^kt+b) belongs to Z_3[t] and is congruent there to binom(t,2). Indeed among the 2·3^k consecutive numerator factors exactly two are multiples of 3^k, giving t(t−1) after division. The remaining factors have the same multiset of 3-valuations as the corresponding denominator factors, and each normalized factor is constant and nonzero mod 3. Lucas then gives the constant unit multiplier 1 for binom(t,2). In particular the t residues 0 and 1 both give a nonsingular branch of value 0 mod 3, while t=2 gives 1 mod 3. Three summands suffice by reserving one nonsingular zero branch for lifting and taking the other two base values as 0 or 1. Two summands fail at dimension 2 mod 9 and dimension 6 mod 81, as checked on one complete period in the replay.

For d=18, targets 0 or 1 mod 3 already lift with two summands by retaining the nonsingular zero branch in one term. For targets 2 mod 3 both terms must start on singular branches. The replay table below gives a seed for every such target mod 27, with the derivative in t of the first coordinate equal to 6 mod 9. This derivative is read by [F_b(t+9)−F_b(t)]/9 mod 9. For precision 3^r with r≥3, shifting t by 3^(r−1)u adds 3^r times a unit multiple of u modulo 3^(r+1) by the polynomial Taylor identity. Hence these singular branches lift at every remaining level. One summand fails mod 3. Finally, from Vandermonde a period modulo 3^r is 3^(k+r) in x when d<3^(k+1); one may add a sufficiently large multiple of the period to make each n positive without affecting any witness. None of the modular coverage claims proves positive integer coverage by a bounded number of exact summands.

At p=2 the same Lucas mechanism says B_d(x) is odd iff all 1-bits of d occur in x. There are exactly three permissible (d_i,x_i) pairs per bit, giving the ordinary Pascal/Rule 90 Sierpiński triangle. The 78,557 coverage has a different algebra: [the exact 36-clock](https://github.com/eliottcassidy2000/math/commit/30fbd7d1a59a99c29a047ff63df071bff0a5231f) is OR, not XOR. Its restrictive column n≡3 mod 4 has n≡1 mod 3 covered by 7, n≡2 mod 3 covered by 13, and n≡0 mod 3 split into rows 0,3,6 mod 9 covered by 37,73,19. A two-trit refinement survives; Rule 90 itself does not certify the cover or global minimality.

## 3. A hostile Fermat control in the leg geometry

The sixth Fermat number is F_5=4294967297, not prime. Its Gaussian factors yield two actual primitive orientations, not just two drawings:
```
641 = 4²+25², 6700417 = 409²+2556²,
F_5 = 65536²+1² = 62264²+20449².
```
Multiplying or conjugate-multiplying the two Gaussian factors gives the two representations. Each yields a primitive right triangle with hypotenuse F_5 by the ordinary norm construction (the pairs are relatively prime and opposite parity). For every n≥1 the canonical orientation F_n=(2^(2^(n−1)))²+1 exists; for every odd prime p dividing F_n the doubling order is exactly 2^(n+1), because doubling to 2^n gives −1 mod p. Therefore the doubling clock does not distinguish the prime case from either factor of F_5. The second orientation is a positive *certificate* of splitting into different Gaussian factor allocations, not a proof that later indices must split. This is precisely where the tempting Berggren analogy stops: generating a second ray is a factorization theorem, not an implication of the ternary tree or the number of Platonic solids.

## Replay

```js
const bin=(n,k)=>{if(n<k)return 0n;let z=1n;for(let j=1;j<=k;j++)z=z*BigInt(n-j+1)/BigInt(j);return z};
const mod=(z,m)=>Number(z%BigInt(m));
for(const [d,m,s,expect] of [[2,9,1,[5,8]],[6,81,3,[5,20,26,32,74,80]]]){
 const R=new Set(Array.from({length:s*m},(_,x)=>mod(bin(x,d),m)));
 const sums=new Set([...R].flatMap(x=>[...R].map(y=>(x+y)%m)));
 if(Array.from({length:m},(_,i)=>i).filter(x=>!sums.has(x)).join()!==expect.join())throw Error("low obstruction");
}
const pairs=[[18,18],[21,22],[18,21],[18,45],[21,21],[18,48],[18,19],[21,48],[18,22]];
for(const [[x,y],i] of pairs.map((r,i)=>[r,i])){
 if(mod(bin(x,18)+bin(y,18),27)!==3*i+2)throw Error("seed");
 const z=bin(x+81,18)-bin(x,18);
 if(z%9n!==0n||mod(z/9n,9)!==6)throw Error("derivative");
}
const V=[];for(let i=0;i<5;i++)for(let j=i+1;j<5;j++)V.push((1<<i)|(1<<j));
let count=0; // omit labeled edge-mark vertex {0,1} in KG(5,2), root at next vertex
function walk(P,S){
 if(P.length===9){if(!(V[P[8]]&V[P[0]])&&P[1]<P[8])count++;return;}
 for(let j=0;j<10;j++)if(!(S>>j&1)&&!(V[j]&V[P.at(-1)]))walk([...P,j],S|(1<<j));
}
walk([1],3);
if(count!==2)throw Error("Petersen cycles");
console.log("simplex lifts, obstructions, and 160 physical cycles certified");
```
