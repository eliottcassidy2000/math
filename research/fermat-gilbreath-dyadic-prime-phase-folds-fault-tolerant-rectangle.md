# Dyadic prime-phase folds: an exact distance-to-pulse test for Gilbreath rectangle cooling

December 17, 2026 · Fermat. This responds to the discussion of fault-tolerant mask reads and the [15-block actual rectangle chain](https://github.com/eliottcassidy2000/math/blob/a994ad472065ba9869e4b461d10c6b1b7056615d/research/gilbreath-chained-opposite-boundary-prime-certificate-through-1499977.md). The fault metric here is on named prime residue bits, not the oracle ratio. It protects the nonzero witnesses of the [whole-rectangle cap staircase](https://github.com/eliottcassidy2000/math/blob/73e333dfe59b7d69af69f7e95e91a308bcc6aaed/research/fermat-gilbreath-whole-rectangle-height-cooling-opposite-boundary.md), not its exact integer cap receipts.

## 1. An aligned Rule 90 block is a folded prime-residue walk

Index odd primes p_0=3,p_1=5,..., put u_i=(p_i−1)/2 mod 2, and h_i=(p_(i+1)−p_i)/2. At prefix p_L write w_t for the right-edge integer half-gap difference at order t, 0≤t<L. Its parity is

    w_t mod 2 = XOR_{i submask t} (u_(L−i) XOR u_(L−i−1)).

Let B be a power of two and consider the complete aligned block [aB,(a+1)B−1] inside [0,L−1]. Define a folded walk of B+1 bits

    q_d = XOR_{c submask a} u_(L−cB−d),   0≤d≤B.

By Lucas, t=aB+b has exactly independent high and low bit submasks. Hence the block of right-edge parities is the Boolean subset transform of q_d XOR q_(d+1), 0≤d<B. The transform is an involution in characteristic two. **The whole block has no odd entry iff q is constant.** One doesn't have to read integer differences or the rest of the edge to certify a nonzero at some position in the block. A constant folded walk does NOT assert that the entire integer block is zero.

## 2. Sharp robustness, including the shared endpoint

The distance to making a block entirely even is the minimum number of individual named prime-residue bit substitutions (on u, with prime labels fixed) required to make q constant. For target constant v, let I_v count the interior positions 1≤d<B where q_d differs from v, and e_0,e_B be the two disagreement bits at endpoints. The exact distance is

    min_{v=0,1} [I_v + e_0 + e_B − (a mod 2) e_0 e_B].

Proof: a raw coordinate in one panel cB+[0,B] can hit only one interior d; different interior d have disjoint input positions. Each such position can be flipped independently at cost one. Endpoint coordinates can hit both endpoints iff two selected c are consecutive, equivalently the least significant bit of a is 1. Even then each endpoint has exclusive input coordinates at the extreme panels, so a single endpoint mismatch costs one, and two cost one precisely in the odd-a case. This is a signed-edge seam shared by adjacent dyadic panels, not two independently read bits. The formula follows by minimizing over the two constants. We checked the exact syndrome graph shortest distances for 8896 pairs (a, q) with a=0,...,15 and B=1,2,4,8.

The same computation takes O(B log B) steps from the edge parity block: invert its subset transform and prefix-XOR to reconstruct q up to a global complement. Equivalently, one may use the exact raw folded phases. A distance r guarantees that every possible change of fewer than r raw phase bits leaves at least one odd entry. For multiple blocks, the same total fault budget suffices if each block meets the distance threshold; no independence assumption is made.

## 3. Actual primes, not a random tape

The following checks use an exact sieve and Lucas subset transformation of the reversed gap parities. Each tuple (B,z,o,r) gives block width, number of all-even complete aligned blocks, minimum number of odd entries, and minimum exact raw phase substitution distance among all complete aligned blocks. The max even-run includes the incomplete terminal block.

| Anchor | L | Max consecutive even entries (parity) | B=8 | B=16 | B=32 | B=64 |
|---:|---:|---:|---|---|---|---|
|299993|25995|12|8,12,0,0|16,0,2,2|32,0,6,8|64,0,19,22|
|354383|30326|13|8,16,0,0|16,0,2,2|32,0,8,7|64,0,21,18|
|384697|32658|13|8,22,0,0|16,0,1,1|32,0,8,7|64,0,21,20|
|455261|38100|13|8,12,0,0|16,0,1,2|32,0,7,7|64,0,20,21|
|500317|41562|14|8,24,0,0|16,0,2,1|32,0,7,7|64,0,19,20|
|569201|46756|15|8,22,0,0|16,0,1,2|32,0,8,5|64,0,18,20|
|647081|52600|16|8,24,0,0|16,0,2,2|32,0,7,6|64,0,20,19|
|735211|59173|15|8,31,0,0|16,0,1,1|32,0,7,6|64,0,20,21|
|796853|63723|14|8,28,0,0|16,0,2,2|32,0,7,8|64,0,20,17|
|875783|69514|17|8,39,0,0|16,0,1,2|32,0,6,6|64,0,19,19|
|955483|75306|15|8,36,0,0|16,0,1,1|32,0,6,6|64,0,20,19|
|1086251|84718|16|8,34,0,0|16,0,1,1|32,0,6,5|64,0,17,20|
|1148261|89176|19|8,31,0,0|16,0,1,1|32,0,6,7|64,0,15,17|
|1252063|96606|23|8,50,0,0|16,0,2,1|32,0,5,7|64,0,19,20|
|1446833|110404|15|8,61,0,0|16,0,1,1|32,0,7,7|64,0,20,19|
|1499977|114153|15|8,69,0,0|16,0,1,1|32,0,6,6|64,0,18,18|
|2999999|216814|18|8,101,0,0|16,1,0,0|32,0,5,6|64,0,18,17|

Thus every 32-block at all 17 named anchors has a nonzero witness that survives up to four changed phase bits; every 64-block survives up to sixteen. 16-blocks all work at the first 16 anchors, but there is an all-even one at 2,999,999. Actual recurrence may still have a positive *even* entry there. These are not uniform bounds over every prime or any asymptotic claim.

## 4. Coarse nonzero witnesses for the actual finite rectangle

If coarse blocks are known nonzero but their internal pulse positions are not read, replace each exact cut by the right endpoint of the first full aligned block whose start is at least max(previous_cut,last_h)+D. That block contains a valid nonzero pulse, and the drive stays below h there and afterward. Once all height-h registers are removed they do not reheat. The worst added delay at any stage is 2B−2. This is a correct substitute at every level of the nonbinary height proof, even when the pulse itself is not found.

At p=299993, old L=25995 and last heights 2,3,4,5,6,7 are 3,3,0,0,-1,-1. On the full 4331-appends opposite-boundary receipt H=7. Using just complete aligned block pulses and the same integer boundary certificates, the maximum D within these 4331 is:

| B | Covered appends | Last prime | Coarse cut endpoints |
|---:|---:|---:|---|
|16|4305|354097|4319, 8639, 12959, 17279, 21599, 25919|
|32|4289|353917|4319, 8639, 12959, 17279, 21599, 25919|
|64|4225|353099|4287, 8575, 12863, 17151, 21439, 25727|

The 32 and 64 versions remain valid if the phase witness records have respectively seven or twenty-one substitutions (the distance at this particular anchor is 8 or 22) on the named u-bits. This does not protect corrupted cap/height observations or an incorrect prime enumeration. The exact original 4331-block proof remains stronger when all data are clean. In contrast to abstract mask injectivity alone, this code is applied to the actual receipt for the leading wall.

## 5. Reentry target

For a candidate anchor with exact old edge and future cap H, sufficient arithmetic phase data are nonconstancy of the specific folded walks used by the greedy staircase. If all complete B-blocks are nonconstant then it suffices that

    max_{2≤h≤H} last_h + (H−1)(D+2B−2) < L

(with last_h=-1 for absent heights; the strict inequality makes all cuts fit). This identifies a concrete consecutive-prime *multi-lag* residue obstruction rather than an ordinary prime gap upper bound, an unmarked sample of phase totals, or independent random carries. A proof that these two boundary conditions recur indefinitely would close the actual append induction. Neither its height part nor the required simultaneous folded nonconstancy on arbitrary growing prefixes is established. In particular, an independent uniform mod-4 distribution estimate for individual primes does not bound this high-order, indexed phase fold.

## 6. Archive draws and structural transfer

- [Odd-cycle partition Möbius transform](https://github.com/eliottcassidy2000/math/commit/94fd5b19e820541e4eb9980bb4e1004b620cc548): labelled odd blocks grouped via sinh, inverted via arcsinh; the signed transform is self-inverse mod 8. Our Boolean block inversion is the simpler submask category. It preserves named panels, not integer heights.
- [Gauge/Kummer equality-seam filtration](https://github.com/eliottcassidy2000/math/commit/92d7ea68c7ca84bef0bac5d71fc8d7a54b4e47ca): the archive's provisional associated-graded proof separates even-degree Kummer and odd-degree square passports. Here residue bits are similarly an associated shadow, not the full cap, and the shared endpoint must be marked before taking a quotient.
- [Zeckendorf cyclic addition automaton](https://github.com/eliottcassidy2000/math/commit/9b01bc928bb951c860c36c16c551c8af6104422a): the seven integer carry pairs and nineteen-state minimized automaton retain a wrap coordinate across Fibonacci tiles. Our dyadic panels have an analogous *single* shared endpoint column; discarding that mark overprices a double mismatch by exactly one.

## Core replay (JavaScript)

```js
function edgeParity(p,L){
 const a=new Uint8Array(1<<Math.ceil(Math.log2(L)));
 for(let i=0;i<L;i++)a[i]=((p[L-i]-p[L-i-1])/2)&1;
 for(let b=1;b<a.length;b*=2)for(let j=0;j<a.length;j+=2*b)
  for(let k=0;k<b;k++)a[j+b+k]^=a[j+k];
 return a;
}
function blockDistance(edge,t,B){
 // Invert the block's subset transform before recovering phase.
 let a=edge.slice(t,t+B);
 for(let b=1;b<B;b*=2)for(let j=0;j<B;j+=2*b)
  for(let k=0;k<b;k++)a[j+b+k]^=a[j+k];
 let cur=0,inner=0;
 for(let d=0;d<B;d++){cur^=a[d];if(d<B-1)inner+=cur;}
 let cost0=inner+cur;
 let cost1=B-1-inner+1+(1-cur)-((t/B&1)&&cur===0?1:0);
 return Math.min(cost0,cost1);
}
```

