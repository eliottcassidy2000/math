# The leg-15 cube gate and the Moore split projector

This applies the [30240 gate](../square_sum_cube_defect_packets_20261204/README.md) to the [rotation's primitive-triple branch](../pythagorean_handoff_split_rotation_20261204/README.md). A leg is not a degree. All Moore statements here concern diameter two. See [Less is Moore](https://arxiv.org/abs/2610.04815) for the existence status.

## 1. Two crossing tests

Write the primitive triple as (t,b,b+1) for odd t≥3, where b=(t²−1)/2. Encode a candidate Moore degree by d=(t²+3)/4, so b=2(d−1). The matrix identity for a diameter-two Moore graph is A²+A=(d−1)I+J. On the sum-zero space the roots are (−1±t)/2. For d>2 the discriminant must be a square: otherwise the two conjugate eigenvalues have equal multiplicity, and the trace would give d−d²/2=0. Their integer multiplicities then imply t divides d(d−2), and 16d(d−2)=t⁴−2t²−15 gives t|15. Consequently the nontrivial candidates are t=3,5,15, giving d=3,7,57. Degree two is exceptional: the balanced spectrum permits t=√5, and the diameter-two example is C5.

For coordinate cubing the three sides, the defect is −3(tb(b+1))². Modulo 30240 it closes iff 8|b and 7|tb, since 7 cannot divide a primitive hypotenuse. In the leg parameter, this is t=±1 mod 8 and t=0,±1 mod 7. In degree coordinates it is d=1 or 13 mod 28. The two lanes have different causes: d=1 mod 28 has 7|b; d=13 mod 28 has 7|t. The first lane is exactly 56|(d−1).

| Leg | Candidate degree | 30240 closure | Moore spectral test |
|---:|---:|---|---|
| 3 | 3 | neither extra gate | passes; Petersen |
| 5 | 7 | neither extra gate | passes; Hoffman–Singleton |
| 7 | 13 | passes, with 7 on the odd leg | fails |
| 15 | 57 | passes, with 7 on the even leg | passes; existence open |

The cube gate alone is periodic. It is the intersection with t|15, not the cube gate alone, that leaves just t=15 among nondegenerate branches. Its two sides b=112 and c=113 give d−1=56 and d=57.

## 2. Why the cube modulus 56 is also a Moore projector modulus

For any of the integral spectral candidates let r=(t−1)/2, so the roots on the sum-zero module are r and −(r+1). They satisfy d−1=r(r+1); the same factors appear as the consecutive half-angle parameters of the triangle. Modulo d−1 the operator P=−A is idempotent on the sum-zero module, since J vanishes there. Modulo r its image is the negative-eigenvalue summand; modulo r+1 the image is the positive-eigenvalue summand. This is a switch of which eigenspace survives, not just a numerical factorization.

For t=15, the two factors are 7 and 8. The scalar CRT idempotents modulo 56 are 8 (1 mod 7, 0 mod 8) and 49 (0 mod 7, 1 mod 8). In terms of the spectral idempotents E_+=(A+8I)/15 and E_−=I−E_+, valid on the sum-zero module modulo 56, the exact identity is P=49 E_+ +8 E_−. The root multiplicities are 1729 for +7 and 1520 for −8: the sum is 3249 and 57+7·1729−8·1520=0. These ranks reduce unchanged at 2 and 7 because E_± already split the sum-zero lattice over Z[1/15] as direct summands. Therefore P has image rank 1729 modulo 8 (and modulo 2) but rank 1520 modulo 7. The image is a projective module over Z/56, but is not free; P cannot be the reduction of an integral idempotent on the sum-zero lattice, since an integral direct summand has the same rank modulo both primes.

The same phenomenon already occurs for the existing Hoffman–Singleton graph: modulo d−1=6 the two ranks of P are 21 at 2 and 28 at 3. Thus this rules out a construction requiring one uniform integral projection for the two residue views, not a degree-57 graph. It is the algebraic counterpart of freeing the third component: two locally valid reports need not use the same surviving coordinates.
