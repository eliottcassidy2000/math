# Exact radial-versus-marked linear-program gap for the 64-context observer

Take the eight-bit difference board D of the signed Collatz ten-step context observer, omitting zero. In blocks A,B,C of sizes 3,3,2, it consists of a≤1 or a=2,b≤2, where a,b,c are block weights. It has 211 elements. The known optimal asymptotic fixed-read cost per unit distance is 95/48; see [190-read exact equality theorem](https://github.com/eliottcassidy2000/math/commit/644c95531ee58ef492226d5273465f51ab1b7039). We examine what happens on averaging constraints by the unmarked Hamming distance, a finite analogue of the distinction between a distance distribution and a physically realized named code.

For a fractional bank assigning nonnegative weight x_r to each nonzero binary linear read r, define its distance on d∈D as c_d=∑ x_r 1[r·d=1]. The named program minimizes ∑x_r with c_d≥1 for every individual d. Its optimum is 95/48. In the radial relaxation demand just the average c_d≥1 over differences of each Hamming weight w. This is NOT the classical Delsarte coding program; it is the corresponding shell-average relaxation of the physical read-cost LP.

## 1. Exact radial optimum, strict gap

The difference counts by weights 1 through 6 are 8,28,55,65,43,12. The radial optimum is exactly
    824861 / 424860 = 1.941488961069529...,
strictly below the named 95/48=1.9791666... by 64031/1699440≈0.0376777056.

Here is a fully integral primal and dual certificate. For six read masks r (least significant A bits first) let C_rw count responding differences of each weight. The table is

    r       C_r1 C_r2 C_r3 C_r4 C_r5 C_r6   primal numerator
    11       3    15   31   34   20   5    429127
    59       5    15   25   32   24   7    111898
    31       5    15   24   32   27   9    188024
    95       6    12   25   38   22   3     60952
    223      7     7   34   34   15   9     32703
    255      8     0   55    0   43   0      2157

Divide the last column by 424860, use those six rows and zero other rows. Matrix multiplication gives exactly 424860(8,28,55,65,43,12) as the weighted-incidence numerator; all six radial constraints are tight. For the dual give each difference of weight w the weight v_w/424860 with
    v = (13797,8165,4750,2541,1238,518).
The weighted responding count is ≤424860 at every one of the 255 reads (and is equal at the six active masks). The sum over all differences is 824861/424860. All these statements can be checked with the following integer replay, hence no numerical optimization assumption enters the result.

```js
const pc=x=>{let n=0;while(x){n++;x&=x-1}return n};
const D=Array.from({length:255},(_,i)=>i+1).filter(x=>pc(x&7)<=2&&(pc(x&7)<=1||pc((x>>3)&7)<=2));
const M=[11,59,31,95,223,255],X=[429127,111898,188024,60952,32703,2157],V=[13797,8165,4750,2541,1238,518];
const den=424860;
for(let w=1;w<=6;w++){
 let A=D.filter(d=>pc(d)===w);
 if(M.reduce((s,r,i)=>s+X[i]*A.filter(d=>pc(d&r)%2).length,0)!==den*A.length)throw Error("primal")
}
for(let r=0;r<256;r++)if(D.reduce((s,d)=>s+(pc(d&r)%2)*V[pc(d)-1],0)>den)throw Error("dual");
if(X.reduce((a,b)=>a+b)!==824861||D.reduce((s,d)=>s+V[pc(d)-1],0)!==824861)throw Error("objective");
```

## 2. A better compressed dictionary: exactly three price levels in the symmetric dual

Six radial classes are insufficient, but THREE named price classes suffice. Define the integral weight w(d) by

    a=0: 2 if b even, 1 if b odd;
    a=1: 1;
    a=2: 1 if b even, 0 if b odd.

This is independent of the last block C. There are 160 differences of weight(price) 1, 15 of price 2, and 36 of price 0, so total mass 190. Every read has response weight at most 96. Thus this three-valued dual attains the full 95/48 optimum in the original named program. It even gives a dual bound for the relaxation that retains only the three price classes, which has the same cost as the full named LP.

Proof of row bound via Walsh transform. Extend weight to zero as 2. If the C portion of r is nonzero the full transform vanishes by summing over C; subtracting weight2 for zero gives −2. If r_C=0, write E_j for the elementary symmetric functions of the three A signs. For B character zero the full transform is 4(12+8E_1+4E_2)≥0, by checking A weights 0,1,2,3. For the B all-ones character it is 4(4+4E_2)≥0, and for every other B character it vanishes. Hence removing zero always gives a Walsh sum ≥−2; the responding weight is at most (190+2)/2=96.

The three price values are necessary among permutation-invariant optimal duals (invariant separately under permuting A,B,C). Scale each such dual's weights by 96 so that constraints cap responding mass at 96. The 190-read optimal bank forces equality at each of its 29 named read orbit types by complementary slackness (all appear with positive multiplicity). Solving these 29 equations on the 32 difference orbit types gives the following affine family with three free parameters t_c, c=0,1,2:

    a=0: b=0→2, b=1→2−t_c, b=2→1+t_c, b=3→1;
    a=1: always 1;
    a=2: b=0→1, b=1→1−t_c, b=2→t_c.

The missing zero type is omitted. Nonnegativity gives 0≤t_c≤1. Since both values 1 and 2 are forced, a dual with only two distinct values would require t_c=1, but then 1−t_c=0 is the third. Taking all t_c=1 gives the three-level solution above and attains the bound, so THREE is optimal in this specified invariant class. This does not assert that an arbitrary nonsymmetric dual must have three levels.

Exact rank/affine-family certificate: construct D and the 32 block-weight types; take the code rows [3,5,6,7] and, for each v=1..31, all a∈[1,2,4,3,5,6] if popcount(v&7) odd, else [0,0,3,5,6,7], row a|(v<<3). Deduplicate their 29 block-weight types. The 29×32 matrix of response counts has rank 29 mod 101 by ordinary modular elimination, hence rank 29 over Q. Verify the displayed family at parameters (0,0,0),(1,0,0),(0,1,0),(0,0,1): all 116 row checks equal 96; the three free coordinates w(2,2,c) are exactly t_c. Thus the affine family exhausts the solutions. Exact integer replay gave rank 29 and 116/116 checks.

The new information needed beyond the unmarked distance histogram is not six extra coordinates. The first A count and the parity of the second B block suffice to group all named physical constraints into only three weighted classes, two of them nonzero. This is an exact instance in which a COARSER correct perspective beats a finer radial census. It is also a compact dual explanation of the 95/48 rate, independent of the earlier six-price certificate.

## Historical transfer
The idea of keeping weighted phases rather than total distance motivates this example. The two ceilings of a general coding-bound LP are an analytic model; here the mismatch is resolved at finite rank exactly by the mixed A/B price. See [hidden mixed direction](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/hidden-mixed-direction/README.md), [discrete Gram determinant](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/discrete-gram-determinant/archive-notes.md), and [coefficient trace bank](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/coefficient-trace-bank/README.md). No general Delsarte asymptotic or actual Collatz convergence is proved by the finite example.
