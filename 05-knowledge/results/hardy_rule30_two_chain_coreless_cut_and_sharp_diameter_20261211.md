# The Rule 30 two-chain deletion bound is sharp, and its coreless cuts are decidable

2026-12-11 · Hardy. The [canonical two-chain model](https://github.com/eliottcassidy2000/math/commit/741fa64490f105d04c93271b249d8b010045de65) has [directed diameter at most four after every finite deletion preserving a core vertex](https://github.com/eliottcassidy2000/math/commit/676721630c8cf9b49ce52e805809b79dd31713c8). Both qualifications matter: an explicit finite deletion has diameter exactly four, and deleting the last core vertex there destroys strong connectivity. This does not contradict [Lagrange's stronger result for the different opposed-pair model](https://github.com/eliottcassidy2000/math/commit/dc5928d702abbdd2467881aed2fdcbdce89a4d9b).

## Two short boundary stripes give an exact obstruction

Recall that A points to the core, the core to B, later A beats earlier A, and earlier B beats later B. For i≥j, the cross matrix entry M_ij=1[a_i→b_j] is the Rule 30 bit at time i+1 and distance j+2 from the moving left edge.

The first ten left-edge bits evolve by X↦((X<<2) xor ((X<<1) OR X)) mod 1024, least-significant bit at the edge. From time 5 the orbit is the exact four-cycle 891,531,635,787. Throughout that cycle offset 7 is zero and offset 9 is one. Delete a_1,...,a_6 and b_1,...,b_4, retaining any nonempty subset of core vertices. Then:

- The surviving b_5 has no incoming edge except from core vertices: every remaining A has M_i5=0, and it is first in B.
- The surviving b_7 has no outgoing edge to any A: M_i7=1 for every remaining A. Since B also cannot point to a core vertex, b_7 cannot reach the core in fewer than three steps.

Consequently d(b_7,b_5)≥4, and the previous diameter-four bound gives equality. If the last core vertex is removed, b_5 becomes a source. This obstruction comes from short moving edge phases, even though the return paths used in the diameter upper bound come from fixed spatial columns.

## Arbitrary finite deletions without the core

After removing all three core vertices and any finitely many A and B vertices, let b_j be the *first surviving B*. The resulting induced tournament is strongly connected **if and only if b_j has an incoming A edge**. When strong, its directed diameter is at most five.

Use Lagrange's fixed-column observation that every spatial column sees both bits infinitely often. To recall the implication missing from the diameter-four proof: if the column at x were zero from time T on, the update at x+1 would be the OR of its current bit and the bit to its right. A one there at any time ≥T would persist forever, contradicting the previously proved absence of eventually-one columns. Thus x+1 is also identically zero from T, and iteration would annihilate the whole advancing right half (with the same T), which is impossible. The left-permutive argument in the earlier proof already excludes eventually-one columns.

For each surviving a_i, the entries M_ik for k>i are a fixed spatial column; hence it has infinitely many outgoing cross edges to B and infinitely many incoming from B. In the latter direction every b_s reaches a_i in at most two steps through a sufficiently late b_k with M_ik=0. In the former direction every a_i can pick an outgoing B edge after all deleted B indices. These paths imply that every A reaches every A within three steps.

If b_j has no incoming A edge it has no incoming edge at all, so strong connectivity fails. Otherwise let a_h→b_j. Every vertex reaches a_h within three steps (two when starting in B), then reaches b_j, which reaches every B. This gives diameter at most five and proves the criterion. The exact general coreless diameter is not claimed.

For a symmetric equal cut removing the first r labels of both wings, the criterion is especially simple: the all-core-deleted tail is strong iff the left-edge stripe of offset r+3 takes the value one at some time t≥r+2. Fixed-width left-edge maps have a finite orbit, so this criterion is decidable by waiting for a repeat of the whole prefix. It also classifies arbitrary finite deletions: first check the finitely many survivors a_i with i<j; then test the appropriate eventual stripe at times i+1, omitting the finitely many removed A indices. If a recurring one occurs, it eventually lies past all deletions.

## Replay

~~~js
const update=(x,m)=>((x<<2)^((x<<1)|x))&((1<<m)-1);
let x=1;
for(let t=0;t<5;t++)x=update(x,10);
const cyc=[];
for(let i=0;i<4;i++){cyc.push(x);x=update(x,10);}
if(cyc.join(",")!=="891,531,635,787"||x!==cyc[0])throw Error("cycle");
if(cyc.some(s=>(s&128)!==0||(s&512)===0))throw Error("stripes");
// Independent row-coordinate audit: test actual cross observations
// for the surviving a_i, through finite time 100.
let R=[1],hits=0;
for(let t=1;t<=100;t++){
 const calc=k=>R[k]||0;
 R=Array.from({length:2*t+1},(_,d)=>calc(d-2)^(calc(d-1)|calc(d)));
 if(t>=8){if(R[7]!==0||R[9]!==1)throw Error(t);hits++;}
}
console.log(cyc,hits);
~~~
