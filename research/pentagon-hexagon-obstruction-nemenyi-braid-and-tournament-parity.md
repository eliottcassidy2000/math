# The second hexagon separates a coherent pentagon from a braided one

This is a follow-up to the archive of *ordered braid transport* and *arithmetic tensor geometry*, not an interpretation of the two drawings. The names refer to strands of earlier work, not to an established equivalence of all their models. The concrete comparison is between [Mac Lane's recorded tournament pentagon](https://github.com/eliottcassidy2000/math/blob/5cda79bbbf7836cb191dd33116748423d9f6980c/05-knowledge/results/mac_lane_tournament_comparisons_20261208/README.md), the [fixed-net Neményi stress](https://github.com/eliottcassidy2000/math/blob/5cda79bbbf7836cb191dd33116748423d9f6980c/05-knowledge/results/five_stress_connection_atlas_20261112/STRESS.md), and the [golden conductor's coherent associators](https://github.com/eliottcassidy2000/math/blob/5cda79bbbf7836cb191dd33116748423d9f6980c/05-knowledge/results/nemenyi_mac_lane_conductor_pentagon_20261209/CLOSURE_AND_ASSOCIATORS.md).

## The test

Use a skeletal monoidal groupoid with objects C_m, central automorphism coefficients in an abelian group A written additively, and trivial action. On least nonnegative representatives write `[x+y]_m` for the reduced sum. Take the archived carry-form associator
```
alpha(x,y,z) = d x floor((y+z)/m),       m d=0.
```
This obeys [Mac Lane's pentagon](https://www.mscs.dal.ca/~selinger/papers/papers/graphical-bib/public/MacLane-natural-associativity-and-commutativity-1963.pdf#page=1). It is a particular normalized cocycle, not a relabeling of a directed five-cycle. A scalar braiding satisfying both [braided hexagons](https://ncatlab.org/nlab/files/JoyalStreet-BraidedMonoidal.pdf#page=8) exists **if and only if**
```
2d=0, and there is a q in A with m q=d.
```
Every compatible scalar braiding in this gauge has the form `c(x,y)=qxy`. In particular a five-primary nonzero class cannot become braided simply by adjoining coefficient roots; a signed order-two class can, but only by ceasing to have involutive crossings.

**Proof.** Take the convention that the associator moves (xy)z to x(yz). The first hexagon gives
```
c(x,[y+z]_m)−c(x,y)−c(x,z) = −d x floor((y+z)/m)
```
because the two carry terms with first argument y cancel. The other hexagon gives the opposite sign on its corresponding carry:
```
c([x+y]_m,z)−c(x,z)−c(y,z) = +d z floor((x+y)/m).
```
Lift a generator past consecutive copies of itself. Before wrap, these identities force c(x,y)=xy c(1,1); on wrap, one gives m q=d and the other m q=−d. Conversely direct substitution verifies both hexagons. The proof uses restrictions to the *same named cyclic subgroup*. A gauge change of product comparisons transports the braiding with the associator; it cannot evade the obstruction for this cohomology class.

## The two archive branches behave differently

- **Neményi / arithmetic tensor geometry.** In the archived single Airy field, the pressure read on a horizontal line is the parabolic companion A(2), while the normalized deviator sampled around a circle gives A(2cos(2π/5)). They are two readings of one stress, not equivalent transports. In the mod-5 conductor, the physical marked-record pentagon is coherent, and the coarse phase C_(5^k) admits five distinct associator choices on the hidden shear coefficient F₅. Of those five choices, **only the zero class can be given a scalar braiding on the coarse clock**. The other four fail both-hexagon compatibility even after any injective enlargement of their coefficients. A *different* repair works: [retain the extra clock digit](https://github.com/eliottcassidy2000/math/blob/5cda79bbbf7836cb191dd33116748423d9f6980c/research/nemenyi-mac-lane-conductor-refinement-gauge-depth.md). The pullback to the full clock is a coboundary there, so the trivial braiding can be transported through a marked gauge. This is not a proof that the physical stress or five-step return becomes trivial.
- **Converse tournament / braided transport.** At a self-converse node, the archive splits off a converse C₂ and allows the coherent sign associator alpha(x,y,z)=(-1)^(xyz). With coefficients {±1} that nonzero class has **no** scalar braiding: there is no square root of −1 in that group. Adjoin a fourth root of unity and it has one: the self-crossing of the nontrivial phase is i (or −i), so two crossings give −1, not identity. Over an odd residue field this mark lies in the prime field exactly when p≡1 mod 4. In particular a tournament label's involutive converse is not itself a coherent braided lift of this sign. A lattice version of the additional mark is multiplication by i on Z[i], whose integer two-dimensional matrix squares to −I. This is a model of the marked comparison, not an assertion about a canonical geometric transport through a tournament.

The Neményi direction comparator `Im(conj(q_i) q_j)>0` sees the oriented deviators and is exactly blind to mean pressure. It therefore cannot decide which of the five conductor associators was used. Likewise, contracting a retained tensor or keeping only the endpoint operator cannot replace the two hexagons in the proof. One needs the cyclic phase, the chosen coefficient module, and the **two** named comparison routes. This scalar calculation does not assert that a noncentral, non-skeletal or richer transport category cannot exist.

## Prior sessions that fix what each test measures

| Earlier work | What survives the bridge |
|---|---|
| [September Collatz pentagon and operator coherence](https://github.com/eliottcassidy2000/math/blob/main/05-knowledge/results/collatz_pentagon_operator_coherence_20260930.md) | A composable endpoint carry is lower-degree data; it does not supply a braid for reassociating four packets. |
| [November fixed-net stress atlas](https://github.com/eliottcassidy2000/math/blob/5cda79bbbf7836cb191dd33116748423d9f6980c/05-knowledge/results/five_stress_connection_atlas_20261112/STRESS.md) and [its tournament sampler](https://github.com/eliottcassidy2000/math/blob/5cda79bbbf7836cb191dd33116748423d9f6980c/05-knowledge/results/five_stress_connection_atlas_20261112/SAMPLING.md) | Four local amplitude parameters and one pressure constant; projection to determinant signs loses pressure, scale, and period data independently of any coherence law. |
| [December 8 Pythagorean Baxter relays](https://github.com/eliottcassidy2000/math/blob/main/05-knowledge/results/pythagorean_baxter_tournament_relays_20261208/README.md) and [prime hexagon versus repeated-prime square](https://github.com/eliottcassidy2000/math/blob/main/05-knowledge/results/prime_hexagon_integral_square_20261208/README.md) | Equality of labelled three-strand operators is stronger than equality of path counts; integral overlap is a further test. |
| [December 8 marked spans](https://github.com/eliottcassidy2000/math/blob/5cda79bbbf7836cb191dd33116748423d9f6980c/05-knowledge/results/mac_lane_tournament_comparisons_20261208/README.md) and [five-input squares](https://github.com/eliottcassidy2000/math/blob/5cda79bbbf7836cb191dd33116748423d9f6980c/05-knowledge/results/mac_lane_tournament_comparisons_20261208/FIVE-INPUTS.md) | Reassociation of a whole marked record is canonical; naturality squares are independent checks when transitions are arbitrary. The sign-twisted skeletal comparison is a different model from the canonical spans. |
| [December 9 golden pressure/deviator pentagon](https://github.com/eliottcassidy2000/math/blob/5cda79bbbf7836cb191dd33116748423d9f6980c/05-knowledge/results/nemenyi_mac_lane_conductor_pentagon_20261209/README.md) and [closure classes](https://github.com/eliottcassidy2000/math/blob/5cda79bbbf7836cb191dd33116748423d9f6980c/05-knowledge/results/nemenyi_mac_lane_conductor_pentagon_20261209/CLOSURE_AND_ASSOCIATORS.md) | Graph-span coherence, physical closure, and the choice of a hidden associator are different. The present two-hexagon check separates those choices further. |
| [December 12 registered tilings](https://github.com/eliottcassidy2000/math/blob/main/05-knowledge/results/ramanujan_tournament_frobenius_registered_seam_tensor_20261212.md) and [December 13 arithmetic tensor packet transfer](https://github.com/eliottcassidy2000/math/blob/main/research/magic_square_character_packets_and_arithmetic_tensor_transfer_20261213.md) | Keep the actual middle alignment and separate local precision from real size. In particular the exchange operation must use the same address on both routes around the hexagon. |
| [Braided transport archive crosswalk](https://github.com/eliottcassidy2000/abstract-structures/blob/adbdee6bde4164aa6345c71c940a5492324b5db7/research/archive-braided-transport-and-arithmetic-tensor-geometry.md) | More entry points for the registration, phase and precision tests; these do not presuppose a universal theory under a single name. |

These are exact finite-category consequences of the cited models. They neither validate a proposed global shtuka nor identify the named programs with the same theory.

## Replay

The following checks 7,908 candidate parameter/trace cases and 1,033,852 hexagon evaluations over small finite cyclic coefficient groups. The derivation above proves the criterion over arbitrary abelian coefficient groups.

```js
const mod=(a,m)=>(a%m+m)%m;
const make=(m,N,d)=> (a,b,c)=>mod(d*a*Math.floor((b+c)/m),N);
let checks=0, cases=0;
for(let m=2;m<=12;m++)for(let N=2;N<=25;N++)for(let d=0;d<N;d++){
 if(m*d%N)continue;
 const A=make(m,N,d);
 for(let q=0;q<N;q++){
  let ok=true;
  outer: for(let x=0;x<m;x++)for(let y=0;y<m;y++)for(let z=0;z<m;z++){
   const c=(u,v)=>q*u*v;
   const f=c(x,(y+z)%m)-c(x,y)-c(x,z)-A(y,x,z)+A(x,y,z)+A(y,z,x);
   const g=c((x+y)%m,z)-c(x,z)-c(y,z)-A(x,y,z)-A(z,x,y)+A(x,z,y);
   checks++;
   if(mod(f,N)||mod(g,N)){ok=false;break outer;}
  }
  if(ok!==(mod(2*d,N)===0&&mod(m*q-d,N)===0))throw Error([m,N,d,q]);
  cases++;
 }
}
console.log(cases,checks);
```
