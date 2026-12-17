# The p=31 gate has an arithmetic endpoint graph

At sixteen total runners there are fifteen moving speeds and the threshold is 1/16. Follow the [older endpoint-cycle program](https://github.com/eliottcassidy2000/math/blob/ae42f1c05f95a62efee128b494545f6a6329ef16/07-reflections/lonely-runner-endpoint-cycle-formal-s384.md) but keep the prime residue and the exact endpoint cost on each arc. This gives an integer-only prefilter for the [p=31 modular gate under investigation](https://github.com/eliottcassidy2000/math/blob/10a87f48f9844256c008096cad4e512771d51480/research/lonely-runner-squarefree-prime-gate-private-time-pruning.md). It does **not** prove that the whole gate clears.

Assume all speeds v_i are positive and prime to 31. If their signed residue classes fail to occupy every class of F_31^×/{±1}, some time a/31 witnesses the conjectured radius: the only possible bad signed product is ±1, and its needed class is missing. Thus a possible counterexample has exactly one speed per signed class.

## Directed forward repair

For a prospective source i choose a_i v_i≡1 mod 31 and go to
```
t_i = a_i/31 + 15/(496 v_i).
```
Runner i has distance exactly 1/16. For another runner j let z be the signed representative of a_i v_j in {−15,…,−2,2,…,15}. There is one possible edge from i to j, present precisely when
```
15 v_j > B(z) v_i,    B(−r)=16r−31,    B(+r)=465−16r.
```
If there is no outgoing edge, t_i is a lonely time. Indeed for z<0 the runner stays in the safe closed interval [−15/16,−1/16] provided its forward displacement is at most (16r−31)/496; for z>0 it stays in [1/16,15/16] provided its displacement is at most (465−16r)/496. Departure from one of these intervals need not be actual failure later, so these are conservative blocking edges. But a counterexample must have positive outdegree at every vertex.

Along any directed cycle the labels multiply to 1 mod 31, and multiplying the strict speed inequalities cancels all speeds, giving ∏B(z)<15^length. Thus no loop or two-cycle can protect the prime grid. The **only** possible label multisets on a three-cycle are {−2,−3,−5} and {−2,−2,+8}. In the first all edges are negative, but two increase speed by fixed factors and one pays for the decreases. In the second the positive overflow is paid for by two cheap doubling moves. The length-four possibilities are given in the replay. These are genuine local possibilities, not counterexamples: for example residues of the speeds (342,60,99) realize the −2,−3,−5 cycle and the exact inequalities; (94,29,4) realizes −2,−2,+8.

## Opposite endpoint and fastest-speed check

The backward candidate is a_i/31−47/(496v_i), where runner i reaches −1/16. Its sufficient inequalities switch the roles of positive and negative signed classes: for z=+r require 47v_j≤(16r−31)v_i and for z=−r require 47v_j≤(465−16r)v_i. At a fastest speed M, the only possible forward blocker is signed −2 with speed >M/15. If it exists, the backward candidate has no +2 blocker; it can fail its corridor test only at +3 (speed >17M/47) or +4 (speed >33M/47). This reduces the fastest-speed gate to two coupled residue marks.

There is also a sign-only family. Multiplication by 2 on the fifteen signed classes has three five-cycles. The product of the doubling-edge signs on any one cycle is +1 since 2⁵≡1 mod 31; hence at least one edge is positive. If all five speeds on one such cycle are at least (15/17)M, choose the source of a positive doubling edge. No forward blocker at negative signed magnitude at least 3 can exceed the required factor 17/15, and positive overflows require a factor at least 15. The +2 edge is safe. Therefore this speed family clears the gate independently of all other ratios.

## Exact short-cycle replay

```js
const U=[];
for(const s of [-1,1])for(let r=2;r<=15;r++)
 U.push([s*r,s<0?16*r-31:465-16*r]);
function sets(n){
 const S=new Set();
 function go(a,m,w){
   if(a.length===n){if((m%31+31)%31===1&&w<15**n)S.add(a.slice().sort((x,y)=>x-y).join(","));return;}
   for(const [z,b] of U)go([...a,z],m*z,w*b);
 }
 go([],1,1);return [...S].sort();
}
if(sets(2).length||sets(3).join(";")!==["-2,-2,8","-5,-3,-2"].sort().join(";"))
 throw Error("short-cycle classification");
console.log(sets(4));
// [-4,-2,-2,-2], [-13,-3,-2,-2], [-14,-5,-2,-2],
// [-6,-2,-2,9], [-10,-7,-2,-2], [-9,-2,-2,6],
// [-12,-11,-2,-2], [-15,-15,-2,-2] (ordering immaterial).
```

The [first-hit Collatz wedge](https://github.com/eliottcassidy2000/math/commit/a579ec3cc517e62d9434e9a25160ad2f9de0dbdf) suggests the directional cost rather than just the final residue; the [pair-colored Gilbreath cycle gate](https://github.com/eliottcassidy2000/math/blob/dd295fedad1c0522634e613df8ff7099458eca16/research/gilbreath-two-hit-balanced-palette-geometric-slack.md) suggests retaining congruence and real inequalities independently; and [the cyclic phase comparison](https://github.com/eliottcassidy2000/math/commit/7b8787b0eae60110eb4879d02ce655249e1165bd) suggests checking the actual product sign on a full doubling orbit. The next finite problem is to combine the two endpoint directions, not to forbid all directed cycles in an unmarked tournament.
