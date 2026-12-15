# Guarded Zeckendorf addresses become actual intersection carries on the determinant cover

In the [Zeckendorf–Ferrers norm box](https://github.com/eliottcassidy2000/math/blob/999bdb2143261fe24be08d259e186205524ac282/05-knowledge/results/zeckendorf_ferrers_three_carries_and_golden_norm_fibers_20261208.md), the norm fixes the total exponent at a split prime, not its marked allocation between the two prime ideals. The [guarded digit construction](https://github.com/eliottcassidy2000/math/blob/999bdb2143261fe24be08d259e186205524ac282/05-knowledge/results/guarded_ternary_ferrers_decimal_metagraph_collatz_20261209.md) preserves the allocation by keeping the slot and its guard before flattening. On the determinant cover there are two actual levels of this comparison: the endpoint bit records the parity of the allocations, while the mixed half-classes read the hidden *integer carries*. This extends the [three norm-neutral moves and coordinate dual probes](https://github.com/eliottcassidy2000/math/blob/9c60df9578d1259b6a6baa1a578891c0e9a8c9be/research/weil-zeckendorf-ferrers-three-norm-preserving-sheet-switches.md) beyond one move of each type.

## A norm-balanced packet of up to twelve moves

Fix one test line L with a smooth conic Q above it, as in the [marked equisingular splitting construction](https://github.com/eliottcassidy2000/math/blob/6674c84c4755d4d10b42a69d128f5bc8fa1a793e/research/eight-plane-det-cover-complete-saturation-by-splitting-test-line.md). Prescribe the X sextic's twelve simple conic roots in distinct free relative-sign orbits. Give each root a type i in {0,1,2}, indicating the stabilizer g_i of the i-th coordinate endpoint. For any subset of the roots, replace each chosen Y root by its g_i translate; leave the others at their X values. Each move has full norm one in a conic coordinate with g_i:z↦−z, and flips exactly the i-th binary half-norm. Products of moves preserve these identities because their supports are in distinct orbits. The same independent-quartic extension and transversality argument as for the single-move line works for *every* subset: on Q each orbit still contains precisely one root from each family. Thus the comparison is geometric, not a reassignment of formal signs to a fixed arbitrary pair.

Let k_i be the number of moved roots of type i, write k_i=2q_i+b_i with b_i in {0,1}, and take the positive lift T⁺ with w=D_X along L. The two norm values there are unchanged for every selection. Its marked endpoint signs are (−1)^b_i, so T⁺·C_i⁺=1−b_i. Along L there are exactly twelve transverse mixed branch nodes, one per root orbit, with labels equal to identity for unchanged roots and to g_i for moved roots. The strict lift intersects each corresponding exceptional curve *once*. Indeed the test line is transverse to both local branches at each crossing (both restrictions have simple zeros), so after blowing up the node its base direction avoids the two branch points on the exceptional P¹ and the cover is étale there. No other exceptional curve is met.

## The integral half-glues are the carry channels

For distinct ports i,j, let E_ij be the sum of exceptional curves whose relative-sign label takes value −1 under the character nontrivial on g_i and g_j. In the [explicit node–coordinate glue](https://github.com/eliottcassidy2000/math/blob/fabbcd7eb6ee6051a18cceae0ed389619f895489/research/eight-plane-determinant-cover-explicit-132-node-glues.md) write
```
U_ij = (C_i⁺ + C_j⁺ + E_ij)/2.
```
The previously named U_01 and U_02 are these for i=0. The third is their sum minus C₀⁺ and the integral exceptional sum on the overlap of their two masks, so U_12 is also an integral class.

The line sees exactly k_i+k_j exceptional sites of E_ij. Therefore the two lifts have exact intersection reads
```
T⁺·U_ij = [(1−b_i)+(1−b_j)+k_i+k_j]/2 = 1+q_i+q_j,
T⁻·U_ij = [b_i+b_j+k_i+k_j]/2           = (q_i+b_i)+(q_j+b_j).
```
The full norm is blind to every move; the endpoint profile is blind to a doubled move at one port; but the doubled move adds one to both incident half-glue reads. This is a genuine boundary correction: the discarded parity of the number of coordinate meetings is restored from the very same line’s exceptional meetings. It is not a claim that ordinary Zeckendorf normalization equals the geometric move.

The three positive pair reads minus one are q₀+q₁, q₀+q₂, q₁+q₂. They recover q by the half-sums with one minus sign; the compatibility condition for arbitrary integer reads is that their total is even (and the recovered q must be nonnegative here). With the endpoint bits this recovers every k_i. Any two **of these natural channels** fail even on guarded selections with equal endpoint profile: for the 01 and 02 reads, q=(1,0,0) and q=(0,1,1) give the same two values and differ on 12. Three natural pair reads are sufficient and necessary; an unrelated weighted encoding is not being ruled out.

## Literally impose the archived guard

Order the twelve roots and use the ordinary guard that selected adjacent slots are forbidden. This is exactly the standard twelve-digit Zeckendorf support rule, not merely a numerically equal state count. Choose the types cyclically 0,1,2,0,1,2,… . Through the first three sites the five legal masks in slot order are 000,100,010,001,101, as in the [five-cell Ferrers/tournament calculation](https://github.com/eliottcassidy2000/math/blob/999bdb2143261fe24be08d259e186205524ac282/05-knowledge/results/tournament_cube_zeckendorf_ferrers_packing_20261209.md). Their positive-sheet pairings with C₀⁺+C₁⁺+C₂⁺ are respectively 3,2,2,2,1. In that prefix every carry is zero. The first norm- and endpoint-neutral carry is already present in the legal four-slot word 1001: the positions are two separated roots of type 0. It pairs with U_01 and U_02 in two rather than one and leaves the U_12 read unchanged. The older [one-live-carry square-sum chart](https://github.com/eliottcassidy2000/math/blob/999bdb2143261fe24be08d259e186205524ac282/05-knowledge/results/squaresum_ferrers_routed_zeckendorf_fork_20261209.md) preserves a coarse phase and reads an extra seam bit; here the required sidecar is a quantified integral carry, read on the same physical line.

For a small replay the following visits every guarded twelve-slot address. The endpoint-fiber sizes in binary index b₀+2b₁+4b₂ are 49,48,46,46,48,48,46,46, totaling 377. A norm or an endpoint-only report should not be substituted for this marked carry calculation.
```js
let fibers=Array(8).fill(0),total=0;
for(let word=0;word<4096;word++)if(!(word&(word<<1))){
  let k=[0,0,0];for(let i=0;i<12;i++)k[i%3]+=(word>>i)&1;
  let b=k.map(v=>v%2),q=k.map(v=>v>>1);
  fibers[b[0]+2*b[1]+4*b[2]]++;total++;
  for(let i=0;i<3;i++)for(let j=i+1;j<3;j++)
    if(((1-b[i])+(1-b[j])+k[i]+k[j])/2!==1+q[i]+q[j])throw word;
}
console.log(total,fibers);
```
These identities live on the determinant parameter covers across a marked deformation. They distinguish a total, its parity lift, and an integral carry. They do not assert a change in the arithmetic determinant on the test line or a supporting correspondence for the original residue.
