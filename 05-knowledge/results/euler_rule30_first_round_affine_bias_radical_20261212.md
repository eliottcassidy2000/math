# Exact first-round affine budget for Rule 30, with a marked initial parity

Completes [the earlier affine mixing lemma](https://github.com/eliottcassidy2000/math/commit/1cf689028211c34e4edab7ae5efb315bc8a33f67) in the quadratic case. Let P0=sum x_i and Q=P1=P0+sum x_i x_(i+1) on a fair m-site ring, m>=3, over F2. Starting on the full cube or on P0=b, maximize the absolute bias of Q over feasible transcripts of at most k affine queries. Let r be polar rank and a the indicator of nonzero linear response on its radical.

| Initially | m | r | a |
|---|---|---:|---:|
| full | odd | m-1 | 0 |
| full | 2 mod 4 | m-2 | 1 |
| full | 0 mod 4 | m-2 | 0 |
| P0=b | odd | m-1 | 0 |
| P0=b | 2 mod 4 | m-2 | 0 |
| P0=b | 0 mod 4 | m-4 | 1 if b differs from m/4 mod 2, else 0 |

The optimal bias is zero for k<a, and otherwise min(1,2^(k-a-r/2)). Thus if 4 divides m, one initial parity needs m/2−2 more queries to force the next parity, and the other needs m/2−1.

Proof of the general quadratic rule. A restriction with nonzero bias must lose at least a radical dimension, since the active radical linear functional must vanish on its direction. Its projected codimension in the nondegenerate alternating quotient is then at most k-a. Restricting to codimension c can lower polar rank by at most 2c. The absolute quadratic bias is zero or 2^(-rank/2), by summing along the radical and squaring the remaining sum. Attain the bound by cutting out the active radical functional when necessary and deleting one coordinate from each of min(k-a,r/2) hyperbolic pairs. Translate to kill the linear response on the newly created radical: by nondegeneracy modulo the old radical, the polar form realizes all functionals on those independent new directions, and old radical responses do not change on translation. Adaptive transcripts are affine restrictions and hence do not beat this construction.

On the cycle Ax has coordinates x_(i-1)+x_(i+1). For odd m the radical is all-ones with Q-response zero; P0=0 is a complementary symplectic copy. For even m, the two parity-class indicators generate the radical, each with Q-response m/2 mod 2. When m=2 mod 4, the P0=0 hyperplane maps onto the old symplectic quotient, with just the all-ones direction in the radical, so the residual response is zero. When 4 divides m, the hyperplane contains the old radical and also has new radical direction y=(0,0,1,1) repeated: Ay is all-ones and y is even. This exhausts the new radical because the hyperplane projects to a symplectic hyperplane. Its response on the affine slice is Q(y)+x^TAy=m/4+b mod 2. Literal census through m=12 matches the unqueried biases, e.g. at m=4 they are 0 and 1 on the two slices; at m=12 they are 0 and 1/16.
