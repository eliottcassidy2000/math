# Seven uniform displacement probes suffice at bank rank four

This closes the m=4 entry of the [uniform displacement probe budget](https://github.com/eliottcassidy2000/math/blob/cb11adbca6e737e4f1d9fe620d68a0a8ddd8eb98/research/erdos-automorphism-tower-uniform-displacement-probe-budget.md). The model has V of dimension m, center Z of dimension seven, and a marked seam x with responses constrained to the line of z in Z. Each actual probe reads Bv+ec z at v+ex, with B and c arbitrary. For rank four one can use exactly seven probes while spanning Z at every v != 0 and seeing x. Seven are necessary because fewer outputs cannot span Z. No claim is made about rank five, rank six, or recurrence of the group tower.

## Construction and exact certificate

Interpret each integer as a binary column (least significant bit first). The coefficient matrices A_1,...,A_4 have these seven columns:

```
65  2  4  8 16 96  1
66  4 72 80 32 67  9
 4  8 16 32 67 70  2
24 112 99 69 10 84 22
```

Take the seam matrix S=(2,0,0,0,2,0,0) in the same notation. It is rank one and nonzero. Choose the coordinate frame so that 2 names z. Probe i uses B_i defined by column i of A_1,...,A_4, and uses the seam coefficient in column i of S. The matrix of outputs at (v,e) is the binary sum of the selected A_j plus eS. All 30 required matrices are nonsingular. The following standalone verifier checks that each sends the 128 inputs to different outputs:
```python
A = [
    (65,2,4,8,16,96,1),
    (66,4,72,80,32,67,9),
    (4,8,16,32,67,70,2),
    (24,112,99,69,10,84,22),
]
S = (2,0,0,0,2,0,0)

def xsum(xs):
    out = 0
    for x in xs:
        out ^= x
    return out

for v in range(1,16):
    for e in (0,1):
        cols = [xsum(A[j][i] for j in range(4) if (v>>j)&1)
                ^ (S[i] if e else 0) for i in range(7)]
        assert len({xsum(cols[i] for i in range(7) if (q>>i)&1)
                    for q in range(128)}) == 128
```

## Why a six-plus-one construction can do it

Use K=F_2[t]/(t^6+t+1), with bit-vector basis 1,t,...,t^5. For v in K define
```
A(v)(a,b) = (va + v^32 b, Tr(32 v^32 a))
```
on K plus one binary coordinate. The integer label 32 denotes t^5 and has absolute trace one. For v nonzero the six-dimensional multiplication block is invertible and the scalar Schur complement is Tr(32 v^63)=1. Thus the larger bank is invertible without seam. Restrict to V spanned by 1,2,4,24 and choose the seam a,b -> 2 times the XOR of coefficient zero and coefficient four of a. Exhaustive verification of this small explicit restriction proves the claimed result. The construction is linear in v because v -> v^32 is Frobenius over F_2, but it is not the previously excluded seven-dimensional field multiplication bank. It borders a six-dimensional block by a trace coordinate, letting the rank-one seam sit in the bordered family instead.
