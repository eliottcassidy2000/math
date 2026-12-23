# All mixed-fault tariffs for the p-color Ferrers observer

Extends Euler's [binary mixed-fault theorem](https://github.com/eliottcassidy2000/math/commit/c93f79529e1c0f0747cf1d4a076175fff9271d91), and the [p-color six-read construction](https://github.com/eliottcassidy2000/math/commit/414de30fbd5cb504204fb1c13d01e0cdeda24cf1), [one-error result](https://github.com/eliottcassidy2000/math/commit/8b89219a34ff5a4a8dbafc2c6f4ba541caf26198). The support restrictions are (1,2,3) on prefixes (3,6,8) of an eight-coordinate field vector. Their difference set has doubled capacities.

## 1. General fixed-linear equivalence, every nonbinary finite field

For any t wrong field symbols and e announced erasures the fixed bank must have minimum distance d=2t+e+1 on all differences. Over q≥3 the exact minimum number of fixed linear reads equals the shortest length of an ordinary linear q-ary code of dimension SIX and distance ≥d.

Lower: the difference board contains the entire six-dimensional subspace obtained by setting any two of the first three A coordinates to zero. Restrict the read matrix to this subspace. Upper: compose the known optimal six noiseless reads with any such code. This equality is valid for arbitrarily many faults and every nonbinary field; no asymptotic argument is needed.

For one announced erasure (d=2): 7 reads by the single parity check, optimal by Singleton. For d=3: 9 at q=3,4,5, and 8 at q≥7. For d=4 (one wrong plus one erasure, or three erasures) the result is exactly 10 at q=3,4,5,7, and 9 at q≥8. Here is a direct proof of the last case.

A length-nine dimension-six distance-four code has three parity-check rows with nine projective columns in PG(2,q), no three collinear. Any arc has at most q+2 points, since the q+1 lines through one point must accommodate the other points. If it has q+2, there are no tangent lines anywhere; take an external point and count arc points on its lines in pairs. This makes q+2 even, impossible for odd q. Thus nine is impossible for q=3,4,5,7. For q≥8 a nondegenerate conic has q+1 points, no three collinear; choose nine of them and take the parity-check kernel.

For q=3,4,5,7 choose ten points of the elliptic quadric in PG(3,q). Explicitly take the q² affine points (u,v,1,N(u+θv)), where N is the field norm from F_(q²), θ∉F_q, plus (0,0,0,1). No three are collinear: on a nonvertical affine line the equation for the last coordinate is a quadratic with nonzero leading coefficient N(direction). A vertical line has at most one affine graph point; the only chosen point at infinity is the vertical direction. The ten chosen points can include (0,0,0,1), (0,0,1,0), (1,0,1,N(1)), (0,1,1,N(θ)), which span four dimensions. Their parity-check kernel is therefore [10,6,≥4]. This attains the lower bound.

Combining Euler's binary endpoint, the rows (one erasure; one error/two erasures; one error+one erasure/three erasures) are

    q=2:     8,11,12
    q=3,4,5: 7, 9,10
    q=7:     7, 8,10
    q≥8:     7, 8, 9.

For every t,e, all q≥3 with q+1≥6+2t+e attain exactly 6+2t+e fixed reads by extended Reed–Solomon evaluation and Singleton. The field requirement for this general construction is sufficient rather than universally sharp.

## 2. General adaptive theorem, all t,e for sufficiently large fields

For every fixed t,e and sufficiently large q, the exact adaptive read complexity is

    4+2t+e,

with one wrong symbol counted twice and one announced erasure once. The construction does not require rereading any query.

Lower bound (even arbitrary nonlinear queries): after three truthful replies there are at most q³ transcripts, but N_q=1+8(q−1)+25(q−1)^2+30(q−1)^3>q³ states. Two clean candidates share a prefix. In at most 2t+e further replies an adversary can produce a common transcript: erase up to e; for differing correct answers on the remaining queries, choose either candidate's answer, alternating so each accrues at most t errors. Identical answers cost no error. On an adaptive branch the same queried form applies to both. Hence 3+2t+e total cannot work.

Upper: take 3+e Cauchy rows over F_q (eight distinct column parameters and 3+e distinct row parameters, disjoint). Every three chosen rows restrict invertibly to each of the thirty size-three bases, by the Cauchy determinant. Read successive rows until three nonerased replies have arrived. Say e0 erasures were spent, using 3+e0 reads. For s=0..min(3,t), there are at most
    n_s = 30 binom(3,s)(q−1)^s
candidates whose three correct values differ at s places from the received values. Every smaller support extends to a size-three base. Candidate s has t−s errors remaining.

Use R=2t+e−e0+1 additional linear reads, selected as one bank after this prefix. For two candidates in layers s,s', a common received tail is impossible if their response tails have distance greater than
    (t−s)+(t−s')+e−e0.
Equivalently they can agree at at most s+s' of the R positions. This is the multi-layer version of the clean/dirty rule.

For R independent uniform linear functionals, the probability that a fixed nonzero difference has zeros in at least s+s'+1 positions is at most
    binom(R,s+s'+1) q^(−s−s'−1).
A union bound over all candidate pairs is at most
    (900/q) sum_{s,s'=0..min(3,t)} binom(3,s)binom(3,s')binom(2t+e+1,s+s'+1).
This is <1 for sufficiently large q. In particular the crude bound is 57600·2^(2t+e+1)/q. Also exclude any equality of two chosen functionals or equality with an earlier Cauchy row; the extra failure probability is at most [binom(R,2)+R(3+e)]/q^8. For sufficiently large q the sum remains <1, giving distinct physical queries. Choose a bank outside the union by exhaustive search on the explicitly named small candidate list. No efficient runtime is claimed.

The resulting total is (3+e0)+R=4+2t+e, independent of when the erasures hit. The first three successful observations are invertible on every possible base; we never reset the spent error or erasure allowance at a seam. Decoding means find the unique candidate consistent with the observed replies, known erased positions and global fault budget.

## Archive transfer

- [Named Petersen seam overlap](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/petersen-seam-observation/README.md): an announced fault budgets the actual missing incidence, not a second independent local fault at every overlapping cover.
- [Pascal time repair and the quadratic apex mixed erasure model](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/exact-vs-noisy-traces/README.md): place the code at the actual observation layer; distance-four from projective caps produces a different exact geometry from a repeated-root temporal twist.
- [Gauss deterministic fixed-order pattern compiler](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/gauss-saturated-xor-expander-fixed-order-marking.md): the conditional bank is chosen only after a common prefix; row-pattern coverage is distinct from fixed global read rank.
- [Euler's mixed fault tariff](https://github.com/eliottcassidy2000/math/commit/c93f79529e1c0f0747cf1d4a076175fff9271d91) is the binary endpoint. The general q-ary theorem shows the difference between fixed and adaptive persists at every finite fault order, not just at one fault. These are local finite-observer theorems, not infinite Collatz descent or a proof of an absolute-shtuka object.