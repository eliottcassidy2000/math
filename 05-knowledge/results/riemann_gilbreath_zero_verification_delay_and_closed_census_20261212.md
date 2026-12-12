# Identical closed zero fibers can have different verification delays

Let D=I+S on binary tapes, the exact absolute-difference rule on binary values or on the divided 0/2 sea. A *legal line* has no neighboring ones; a legal ring tests the wrap too. Use F₀=0,F₁=1 and L_m=F_(m−1)+F_(m+1). The [binary Fibonacci tape and streaming-state calculation](./riemann_fibonacci_tournament_gate_gilbreath_and_petersen_read_budget_20261212.md) distinguishes legal seeds from observable outputs. Here we distinguish legal infinite zero continuations from how long a line needs to verify them.

## Sharp verification delay on a line

At depth h, the monic zero recurrence extends the first h bits uniquely. Let B be the least power of two ≥h. Since D^B=I+S^B, every such extension is B-periodic. For B≥4 the exact worst-case number of consecutive zero outputs needed to certify legality of that infinite zero extension is **B+1−h**. Those observations determine all sites through index B+1, enough to check every edge of the period including the wrap.

For sharpness put m=B/2. On one m-block use an alternating word starting with 1, and on the other repeat its complement. This line word has 00 at its middle and no 11 before the first wrap, which is 11. Its B-periodic extension is killed by D^(m+1): D^m produces the all-ones row, and D kills it. It is also killed by D^h since h≥m+1. The line can therefore be consistent with zeros up to length B, but legality fails at length B+1. At h=1 one observation is required; at h=2 all three legal seeds already have legal repetition, so none is necessary.

In particular both depths m and m+1 have exactly the **same** legal zero inputs on the 2m-ring: the L_m doubled legal m-cycles. At depth m+1, D^m first measures the xor of the two halves, and the extra difference only forces that xor constant. The all-ones xor would require complementary alternating halves and gives a forbidden wrap or midpoint. Thus the closed states agree, despite delay one at depth m and delay m at depth m+1. For m=8 the number is 47 in both cases, but the delays are one and eight zero observations.

The full open taper at h=m+1 is explicit. A line of length m+t with t=q+1 has observed q zeros, forcing its t cross-half xors to equal one bit. The zero bit gives L_m choices after the first repeat tests the wrap. For a one bit and 1≤t≤m, the prefix and its complement must alternate; put k=m−t. If t is odd, each starting bit forces one end of the free tail to be zero, giving 2F_(k+1) more choices. If t is even, one starting bit forces both endpoints zero and the other neither, giving F_k+F_(k+2), with the same convention at k=0. At t=m+1 the offending wrap eliminates the last alternating-complement candidate. Thus at h=9 the counts from zero to eight observations are

    89, 76, 63, 58, 53, 51, 49, 48, 47.

## Ring recursion and the first full periods

Credit the [two-block parity transfer and lift product](https://github.com/eliottcassidy2000/math/commit/f0bb179f266ced795fdf500229b72a6eb9d4b2d6). On a 2m-ring with m dyadic, write the blocks u,v and w=u xor v. At depth m+d the admissible w must satisfy D^d w=0 on the m-ring. The zero w has L_m lifts, the all-one w none. For mixed w, each 1-run forces alternating lane assignments, with two choices. A neighboring zero on either side of a 1-run is forced to zero in both lanes. The leftover zero blocks of length k contribute F_(k+2), multiplying around the ring. Equivalently each maximal zero run of length j contributes F_j together with the factor two for the adjacent 1-run. This survives the swapped seam because a mixed word has a zero run pinning that relative phase. Every nonzero w produces primitive period 2m, since any smaller period on a power-of-two ring would divide m.

For m≥4 the new xor words at d=2 are the alternating pair; at d=3, the rotations of 0011; at d=4, the rotations of 0001 and 0111, on their shortest period. Lucas's binomial rule or direct application of D on period 2 and 4 verifies that list. Thus the first four counts past depth m are

    d=1: L_m;
    d=2: L_m+2·2^(m/2);
    d=3: L_m+2·2^(m/2)+4·2^(m/4);
    d=4: L_m+6·2^(m/2)+8·2^(m/4).

This identifies the first primitive 16-site states at depth 10, not at 9, even though the open verification delay is already large at 9.

## Upper end: four marked lane parities

For B=2^b≥8, D^(B−4) reduces a B-ring to its four parity lanes. At depth B−3 those four parities must be all equal. At B−2 two alternating lane parities must both be zero, and at B−1 only the total parity must be zero. The signed hard-core transfer is T(z)=[[1,z],[1,0]]. By the usual parity-character average, the exact cumulative counts C(h) of legal zero inputs are

    C(B−1) = (L_B−1)/2,
    C(B−2) = (L_B+2L_(B/2)−1)/4,
    C(B−3) = (L_B+2L_(B/2)−5)/8,
    C(B−4) = (L_B+2L_(B/2)+4 U_(B/4)+4 L_(B/4)−5)/16,

where U₀=2,U₁=3,U_(j+2)=3U_(j+1)+U_j.

For the last two identities, on a repeated four-lane block the all-positive and all-negative weights give traces L_B and −1. Two opposite negatives give L_(B/2) and there are two such masks; two adjacent negatives give −1 and there are four. These eight even masks are exactly the characters annihilating the allowed all-equal parity vectors at depth B−3. Add the four single-negative masks (block trace 3, determinant −1) and the four triple-negative masks (block matrix cyclically equivalent for traces to −T(+1), power B/4 even) to get B−4. The one- and two-lane cases are the corresponding short averages.

The complete 16-site census, from depth 0 to depth 16, is consequently

    1,1,3,3,7,7,15,23,47,47,79,95,175,287,575,1103,2207.

This is a count of labeled closed states in the binary sea. With the even-cycle triangle gate, these are also exact marked tournament states; no assertion here applies to prime-difference magnitudes or to unmarked tournament isomorphism classes.

## Direct replay of the two 16-scale tables

```js
const L=16, mask=(1<<L)-1, H=Array(L+1).fill(0);
for(let x=0;x<=mask;x++){
 if(x&(x>>1)||(x&1)&&(x>>(L-1)&1))continue;
 let y=x,h=0;while(y){y^=(y>>1)|((y&1)<<(L-1));h++;}
 H[h]++;
}
const cumulative=H.map((_,i)=>H.slice(0,i+1).reduce((a,b)=>a+b,0));
if(cumulative.join()!=="1,1,3,3,7,7,15,23,47,47,79,95,175,287,575,1103,2207")throw Error(cumulative);
let taper=[];
for(let q=0;q<=8;q++){
 let count=0;
 for(let x=0;x<1<<(9+q);x++){
  if(x&(x>>1))continue;
  if((x^(x>>1)^(x>>8)^(x>>9))&((1<<q)-1))continue;
  count++;
 }
 taper.push(count);
}
if(taper.join()!=="89,76,63,58,53,51,49,48,47")throw Error(taper);
```
