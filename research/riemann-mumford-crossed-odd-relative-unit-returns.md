# Relative unit returns of the Mumford crossed order at odd primes

This follows [the dyadic unit calculation](https://github.com/eliottcassidy2000/math/blob/d1d2e3ee4bc4dd33e4d79f1d528c7ccbfe3d42bb/research/cauchy-hodge-crossed-dyadic-unit-quotient-return-orders.md), [the odd-prime order](https://github.com/eliottcassidy2000/math/blob/0250c1ac66d06796db024464f56cf6d77e51acb5/research/fermat-mumford-crossed-spectral-order-general-odd-primes.md) and [the wild conductor](https://github.com/eliottcassidy2000/math/blob/91c949b36b8d16c55e4c71a484c94e65012f229c/research/hadamard-hodge-wild-three-crossed-order-conductor.md). At discriminant exponent **four** the crossed unit quotient has two possibilities even though the additive groups and conductor exponents agree.

For a totally ramified cubic at 3, write (d=v_3(\Delta)), take an Eisenstein uniformizer with polynomial (X^3+uX^2+vX+w), and set (N=1-u+v-w). The relative unit group is (C_2^2) times the following group:

| Case | Principal-unit part |
| --- | --- |
| d = 3 | C9 × C3 |
| d = 4, N = 1 mod 9 | C3³ |
| d = 4, N ≠ 1 mod 9 | C9 × C3 |
| d = 5 | C27 × C3 |

Thus at d=4 there is a genuine ternary counterpart to the marked dyadic return distinction, now even within one discriminant exponent and one conductor exponent. These are coefficient orders only.

## Proof of the wild row

Put `tau = Tr/3`, `K = ker(tau)`, and let `b=2` for d=3,4 or `b=3` for d=5. The odd-prime order leaves the singleton factor unrestricted. On the other three factors, after dividing by the unit on the empty scalar coordinate, membership in the crossed **units** becomes membership in `(1+3Z_3) × (1+J)`, where `J=3K+3^b Z_3`. These are units since the corrections lie in the radical; geometric series are valid in the complete closed subring. Thus the second scalar and cubic residue fields contribute one C2 each. It remains to compute `U1/(1+J)` for `Ui=1+pi^i O`.

On U2 the local logarithm identifies U2 with pi²O. It takes 1+J onto J: for x in J, every term of degree n≥2 in either series has K-component divisible by 3 and scalar coefficient divisible by 3^b. To see the scalar assertion, write x=3(y+3^(b-1)t) with y in K. The trace of y^m under tau is divisible by 3^(b-2) for m≥2, since tau(y z)=tau(y(z-tau(z))). Terms with at least one scalar factor already have that divisibility. Also n−v3(n!)≥2 and n−v3(n)≥2 for n≥2. Both series preserve J, proving the equality.

The module pi²O is generated over Z_3 by 3,3pi,pi² (it contains 3O, and pi² spans the remaining residue line modulo 3O). In its quotient by J use g=3 and h=pi². The relation from 3(pi−tau(pi)) eliminates 3pi, and the two remaining relations are
```
3^(b−1) g = 0,     3h = tau(pi²) g.
```
A representative for the new U1/U2 coordinate is z=1+pi. Its cube lies in 1+3O. Its log class is the projection onto g with coefficient `log(N)/3`: indeed `tau(log(z³)) = Tr(log(z)) = log Norm(z)`. This identity follows by expanding the convergent logarithm in a splitting field; each conjugate is a principal unit. Thus one adjoins a generator l with `3l = (log(N)/3) g`.

The derivative valuations give d=3 precisely when v3(v)=1, d=4 when v3(v)≥2 and v3(u)=1, and d=5 otherwise. Newton sums give `tau(pi²)=(u²−2v)/3`. At d=3 it is a unit, so g is a unit multiple of 3h and the new extension splits, giving C9×C3. At d=4 it is divisible by 3, so h and g are independent order-3 coordinates; log(N)/3 is zero modulo 3 exactly when N is 1 modulo 9. At d=5 it is divisible by 3, but now g has order 9. The log(N)/3 coefficient is a unit because u,v are divisible by 9 and v3(w)=1. Hence l has order 27, and writing 3h as a multiple of 9l allows a shift of h to make it order 3 and independent. The unit test at d=4 is independent of the uniformizer: it detects whether the lift of the nonzero U1/U2 generator has cube trivial in the quotient, and every element of U2/J then has cube trivial.

## Other odd factors

For p>3 the totally ramified comparison identifies the residue units on the two glued shores; dividing one by the other gives Fp×, hence C_(p−1). There is no defect otherwise. At 3 outside total ramification the remaining pair consists of `(z,z+3a)`, giving relative group `(O/3O)^×`. Its four types are C2³ (three split factors), C2×C8 (unramified quadratic and linear), C26 (unramified cubic), and C2²×C3 (ramified quadratic and linear).

## Exact wild examples

The cubics with coefficient triples (0,−12,3), (3,−9,−3), (3,−9,3), and (0,−9,−3) are Eisenstein at 3 and totally real by their positive discriminants. The middle pair have discriminants 5184 and 1620, each of valuation 4, and norms 1 and −5 modulo 9 respectively. The kernel sizes of the cube and ninth-power maps on the principal part are (9,27), (27,27), (9,27), (9,27); the final principal part has order 81, not 27. To replay, enumerate i+j pi+k pi² modulo 3^b with i=1 modulo 3; reduce powers by the cubic; test the difference from 1 for coefficients all divisible by 3 and tau divisible by 3^b; divide each count by the count for the first power. This is independent of the logarithmic proof.

Neither the return periods nor the conductor establish an integral geometric cycle-image comparison.
