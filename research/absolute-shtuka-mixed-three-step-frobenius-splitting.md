# Two clean adjacent Frobenius splittings do not split the three-step flag

After [ordinary adapted bases](https://github.com/eliottcassidy2000/math/blob/7897ef95c4a12979f84a0851178fc573346d3084/research/littlewood-absolute-shtuka-integral-boolean-splitting-smith-test.md) and the [two-line cyclic obstruction](../05-knowledge/results/shannon-witt-frobenius-retraction-smith-obstruction-20261218.md), an ordered three-step flag has a mixed term. This already occurs over Z_p with its identity Witt Frobenius on coefficients.

In an adapted basis e_1,e_2,e_3 let
     
    Φ e_1=α e_1,
    Φ e_2=β e_2+c_12 e_1,
    Φ e_3=γ e_3+c_23 e_2+c_13 e_1.

Look for an invariant adapted basis e_1, e_2+x e_1, e_3+y e_2+z e_1. These are exact equations, including over every truncation:

    (β−α)x=c_12,
    (γ−β)y=c_23,
    (γ−α)z=c_13+c_12 y.

The first two equations are the two adjacent two-step subquotient tests. For a distinct-eigenvalue integral flag they force unique x,y over Q_p. The third obstruction is the actual mixed sum, not the bare top-right entry. For semilinear Φ replace each occurrence of x,y,z in the α- or β-multiplied terms by σ(x),σ(y),σ(z), so the last right side is c_13+c_12 σ(y). The individual cyclic Smith test can be applied to that transported term after solving the adjacent test, not before.

**Arbitrary delay with unit graded transports.** Let h≥2, α=1, β=1+p, γ=1+p^h, and take

    c_12=p,  c_23=(p^h−p)p^(h−2),  c_13=0.

The two adjacent tests split integrally with x=1 and y=p^(h−2). There is no full integral splitting, since p^h z=p^(h−1) would force z=p^(−1). Over Z_p/p^(h−1) the same x,y and z=0 split the flag. At depth h all possible lifts of y differ by multiples of p^(h−1), which change c_12 y by multiples of p^h only. Therefore **no** finite-depth choice hides the failure at depth h. All three diagonal blocks are units and the bare c_13 gives no hint of the defect.

If one instead sets γ=α=1, β=1+p, c_12=p, c_23=−p, c_13=0, the same adjacent splittings now fail to compose even over Q_p: the mixed forcing is p and the last operator is zero. Keeping ordinary saturated sums and each adjacent equivariance check is therefore not enough; ordered mixed forcing is a separate read. This is a local linear flag model, not a global absolute shtuka.
