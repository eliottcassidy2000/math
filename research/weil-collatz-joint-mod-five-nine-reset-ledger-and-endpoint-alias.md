# A joint mod-5/mod-9 reset ledger, and what endpoint residues cannot count

Use odd-to-odd accelerated hops x_(i+1)=(3x_i+s)/2^(j_i) on positive odd magnitudes, s=±1. Write m_i=4x_i+s and normalize w_i=m_i/s. An M-mark means M divides both endpoint table sizes. [Hardy's single-mark clocks](https://github.com/eliottcassidy2000/math/blob/8bd77dd766db17ec9657e53e3fef7e8325b6779f/research/collatz-persistent-mod-three-occupancy-and-deep-mark-losses.md) give j≡2 (mod 4) at a 5-mark and j≡3 (mod 6) at a 9-mark. Here the **joint** clock counts the reset into a run, including when it was already paid for by a 5-mark. The endpoint limitation below covers every fixed odd modulus, even when the two total clocks are supplied. No descent theorem for an arbitrary orbit is claimed.

## The mod-9 register uses precisely the last two clocks

The update is
```
w_(i+1) = 1 + 2^(-j_i)(3w_i+1).
```
After j odd, w_(i+1)≡0 mod 3; after j even it is 2 mod 3, independent of the prior state. Modulo 9, therefore, after at least two hops,
```
w_i ≡0 mod 9
iff [j_(i−2) odd  and j_(i−1) ≡3 mod 6]
 or [j_(i−2) even and j_(i−1) ≡1 mod 6].
```
An even most-recent clock cannot land at zero mod 9. For an odd most-recent clock, the term 3·2^(-j_(i−1))w_(i−1) is 0 or 3 mod 9 according as the older clock is odd or even; the possible inverses for recent j≡1,3,5 are 5,8,2. Both cases in the display really occur. One consequence is **a 5-marked hop cannot immediately precede a 9-marked hop**: the 5 clock is even, so its landing is nonzero mod 3.

Write E=Σ(j_i−1) over a finite segment. Let M5,M9 be the numbers of marked hops. For every start i of a maximal 9-marked run that has two preceding hops inside the segment, classify it as follows.
- **Odd-side restart:** j_(i−2) odd and j_(i−1)≡3 mod 6. The predecessor i−1 is not 9-marked (this is a run start) and cannot be 5-marked (odd clock). Its excess j−1 is ≥2.
- **Even-side reset:** j_(i−2) even and j_(i−1)≡1 mod 6. Charge the even hop i−2, with excess at least one, **unless it was already 5-marked**. It cannot be 9-marked.

Let R_o count the former and R_e^free the latter with no already-paid 5-mark. These charges are all distinct: within each type the assignment from run start to hop is injective, and the charged clock parities differ across types. The joint law, with no omitted boundary entries except the first two possible run starts, is
```
E ≥ M5 + 2 M9 + 2 R_o + R_e^free.
```
In particular if R counts the eligible 9-run starts, the simpler correction is at least max(0,R−M5). On a nonrepeating orbit the [summable signed carry](https://github.com/eliottcassidy2000/math/blob/443c6f280fd9e2716fa8c550fa14a19dcd9f0d61/research/collatz-moving-table-label-summable-drift.md) gives E=(log₂3−1)N+log₂(x_start/x_end)+O(1) for N hops. Thus the run charges consume the same finite time budget as the marked hops, not separate marginal budgets. A formal pattern showing why the already-paid exception matters is w=0 mod45 with clocks (2,1,3): the successive residues are 35,9,27 mod45, giving a 5-mark, a one-step connector, and a 9-mark. By the parity cylinder and CRT this pattern has actual positive odd realizations on each rail.

## Same endpoints modulo an arbitrary odd M can hide arbitrarily many broken gaps

Call a gap broken when its clock j is even. Given any odd M and any starting residue mod M, there are two finite exact accelerated words on either sign with:
- the same number of hops and same total halving time (hence the same bare multiplier);
- the same start residue mod M and same end residue mod M;
- arbitrarily different numbers of broken gaps, with an even difference.

Write M=3^a Q, gcd(Q,3)=1. Compare blocks A=(1,3), B=(2,2). They act as (9x+5s)/16 and (9x+7s)/16, respectively. Set u=9/16, a unit modulo Q. Repeat each block r times, choosing r any positive multiple of Q·ord_Q(u) (order 1 if Q=1). Then the difference of accumulated offsets is (s/8)·Σ_(i<r)u^i, up to sign. This sum vanishes mod Q because it consists of Q times, or a multiple of Q times, the same full period. Append a copies of the clock-1 hop to both words. Their common slope (3/2)^a preserves the agreement mod Q and kills the offset difference mod 3^a. Since the initial whole-word slopes are equal, this proves equality of the end residues for any common starting residue. For each word the exact clocks fix one 2-adic start cylinder (the standard [marked odd-table inverse](https://github.com/eliottcassidy2000/math/blob/ff21109996514960bedab4199ce69fdfea3a2408/05-knowledge/results/collatz_odd_table_weighted_inverse_20261130/README.md)); impose the chosen odd residue by CRT and take large positive starts. Block A has zero broken gaps, B has two, giving a difference of 2r. These are separate starts: the claim does not branch one labeled integer.

Thus finite endpoint table marks, even with matching total time and odd count, cannot by themselves recover how many internal mod-three tiles broke. This complements [the return-parity relation](https://github.com/eliottcassidy2000/math/blob/ca17781f878ac7d04ea472501f474df5fbcd2390/research/collatz-persistent-table-tile-ballot-occupancy.md), since total clock parity already fixes the parity of the broken count. It also explains which extra data work: the exact affine carry divided by s is Σ 3^(o−1−k)2^(J_k), with J_k the strictly increasing elapsed times before each odd hop. Subtract its first known term, then take the 2-adic valuation to recover the next J_k, and repeat. The named internal carry address is stronger than endpoints modulo any fixed odd M.

The archive cues are [marked tables versus residue walks](https://github.com/eliottcassidy2000/math/blob/f18b1ed15f1eae4c60950eff9522219e9cbb019f/research/weil-collatz-signed-multiplication-table-arcs-and-exact-overlap.md), the [odd-side Rule 90 conductor layers](https://github.com/eliottcassidy2000/math/blob/df7a33e5f03a97788c3a8882dde911e39fe8c3fe/research/rule90-all-odd-side-prime-smith-conductor-recursion.md) that motivate separating prime components, and the [two-ended marked occupancy proof](https://github.com/eliottcassidy2000/math/blob/74371fcc327741b60ddc49af162c073c290ab928/research/collatz-golden-seam-critical-occupancy-with-finite-lookahead.md), where charging each loss matters and endpoint pooling is not enough.
