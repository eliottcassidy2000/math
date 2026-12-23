# Binary Ferrers observer at all error orders: exact 95/48 asymptotic and period 96

Companion to [the 64-state Collatz observer](https://github.com/eliottcassidy2000/math/commit/a20d58060414f7fe446434721283eb7002af3835) and Euler's [mixed-fault result](https://github.com/eliottcassidy2000/math/commit/c93f79529e1c0f0747cf1d4a076175fff9271d91). The earlier finite distance costs are 7,8,11,12 for distances 1,2,3,4.

Write the eight-coordinate masks in three blocks A,B,C of lengths 3,3,2. The difference board D consists of all masks with A weight a≤1, plus those with a=2 and B weight b≤2, with no further restrictions. Include 0 in D, and only nonzero differences enter distance tests. Let M(d) be the minimum number of fixed binary linear read rows (repeated queries counted as separate physical reads) whose response to every nonzero D has weight at least d. Thus d=2t+e+1 is the mixed-fault case.

**Theorem.**
M(d)≥ceil(95d/48). Equality in the underlying rational bound M(d)=95d/48 is possible iff 96 divides d. In particular
    M(48k)=95k+(k mod 2) for k≥1,
    M(95+96k)=189+190k,
    M(94+96k)=187+190k.
The limiting optimal relative distance is 48/95, strictly greater than the binary rank-seven simplex relative distance 64/127 despite the smaller noiseless rank-seven solution. The optimal 190-read bank really uses rank eight.

## 1. Integer dual certificate

Give each nonzero difference x of type (a,b,c) multiplicity
    V=6−b for a=0,
    V=3 for a=1,
    V=3−b for a=2,b≤2.
These are positive integers. Their sum is 570: the three a classes contribute 138,288,144. For every read row r, the weighted number of x∈D with r·x=1 is ≤288. Summing over all read rows yields 288 M ≥570 d, or M≥95d/48.

For clarity the inequality has an elementary Fourier proof, rather than relying on an LP solver. Include x=0 provisionally with weight6. If the C part of r is nonzero the character sum vanishes by summing over C; subtract 6 to remove the zero. If r_C=0, the full character sum is four times
    F_B(6−b)+3 E_1(r_A) F_B(1)+E_2(r_A) F_B(3−b),
where F_B means the unnormalized Walsh transform on the three B bits at r_B, and E_j is the elementary symmetric sum of degree j in the three A signs. The a=2 formula extends to b=3 with zero weight. For B weight≥2 all these affine transforms vanish. For B weight1 the expression is 4(1+E_2)≥0, since E_2=3 or −1. For r_B=0 the expression is 36+24 E_1+12 E_2, nonnegative for every A mask (respectively 144,48,0,0 by A weight0,1,2,3). Removing zero leaves the character sum ≥−6. Therefore the response-one mass is at most (570+6)/2=288.

## 2. Explicit rank-eight equality code: 190 reads at distance 96

Index a row by its B,C part v∈F2^5 and three A bits. For v=0 include the three A masks of weight2 and the all-ones A mask (one each). For every nonzero v include six rows as follows.
- If B parity of v is odd, use all six A masks of weights1 and2 once each.
- If B parity is even, use A=000 twice, the three A masks of weight2 once each, and A=111 once.

Thus there are 4+31·6=190 read rows. On each nonzero v the singleton A signs are balanced, and each of the three pair-A character sums equals 2(−1)^Bparity. At v=0 the singleton sums are −2 and the pair sums zero. Every nonzero difference in D has total row character sum exactly −2:
- a=0: its B,C character is nontrivial, so 4+6 sum_{v≠0}χ(v)=−2.
- a=1: nonzero v contributions vanish; v=0 gives −2.
- a=2: y_B is not 111, so 2 sum_{v≠0}(−1)^Bparity χ_y(v)=−2.
Hence all 211 differences have response weight (190+2)/2=96. The row span is full: differences among the six masks at a fixed nonzero v generate A, then each v is obtained after subtracting its A part.

## 3. Exact period obstruction and further integral rungs

If M=95d/48, the strictly positive dual multipliers force every nonzero difference to have response weight exactly d. For any of the three subspaces U defined by setting two A coordinates to zero, all 63 nonzero U vectors are differences. Restrict all read rows to U; Fourier inversion of the constant response distance shows each nonzero restricted row occurs exactly d/32 times. Indeed the nonzero Walsh coefficient is M−2d and the zero one M; inversion gives 2d/64. Thus 32 divides d. Integrality of M also requires 48 divides d, so 96 divides d. Conversely repeat the explicit 190-row bank.

At d=48 use the rank-seven noiseless bank followed by the binary seven-dimensional simplex code punctured on the 31 nonzero columns from a fixed five-dimensional subspace. The original simplex length127 and distance64 lose at most16 responding positions, giving length96 and distance≥48. Thus the integral obstruction raises M(48) to exactly96. Appending repeated 190-row banks proves the formula for every multiple of48.

At d=95 remove any one row from the 190-row equality bank; distance drops by at most1, and the lower bound is189. At d=94 remove the three pure A weight-two rows. Their sum is zero, so no difference responds one to all three; distance drops by at most2, with 187 reads exactly matching the lower bound. Append any number of equality banks to close both infinite congruence families.

## Independent integer check

```js
const pc=z=>{let p=0;while(z){p++;z&=z-1}return p};
const R=[3,5,6,7], V=[];
for(let v=1;v<32;v++){
 const odd=pc(v&7)%2;
 for(const a of odd?[1,2,4,3,5,6]:[0,0,3,5,6,7]) R.push(a|(v<<3))
}
for(let x=1;x<256;x++){
 const a=pc(x&7),b=pc((x>>3)&7);
 if(a<=1||(a===2&&b<=2)) V.push([x,a===0?6-b:a===1?3:3-b])
}
if(R.length!==190||V.length!==211||V.reduce((s,v)=>s+v[1],0)!==570)throw Error("counts");
for(const [x,w] of V)if(R.filter(r=>pc(r&x)%2).length!==96)throw Error("primal");
for(let r=0;r<256;r++)if(V.reduce((s,[x,w])=>s+(pc(r&x)%2)*w,0)>288)throw Error("dual");
```

This certificate was obtained by orbit-type linear programming and then replaced by an exact primal/dual construction, with no numerical optimizer assumptions in the proof.

## Transfer and next structure

- The earlier 95 echo in the q=7 guard capacity problem is independent arithmetic, whereas 95 here is an exact ratio numerator from the six-dimensional restriction and the pair-A Fourier correction.
- The rank-eight bank beats the best rank-seven asymptotic rate, yet seven is the binary noiseless optimum. This is an explicit micro/macro rank transition as the fault budget increases.
- [Gauss deterministic pattern compiler](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/gauss-saturated-xor-expander-fixed-order-marking.md) provides the broader physical-occurrence distinction; our small bank is a tight weighted occurrence design.
- [Petersen seam observer](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/petersen-seam-observation/README.md) and [exact-noisy traces](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/exact-vs-noisy-traces/README.md) motivate preserving the true difference board through gluing, not replacing it by all differences of all bit vectors.
- Open finite subproblem: determine the exact integer tariff in the remaining residues mod96. No infinite Collatz descent claimed.