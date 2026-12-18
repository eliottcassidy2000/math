# The arbitrary chart obstruction is dual to one unordered root-product ideal

This combines [the all-chart rectangular Smith test](https://github.com/eliottcassidy2000/math/commit/d9ecd98803f8524621ec9af34cc6db71e990fc81), [the residue-cluster count](https://github.com/eliottcassidy2000/math/commit/a3e55d56cebe64a042df93766a6007f7903c7b0b), and [Euler's all-block puncture duality](https://github.com/eliottcassidy2000/math/commit/8c0ec873af0a589a81dbc0b53b27518624e166d0). It packages the arbitrary overlapping chart family into a single ideal, with no preferred ordering of the marks.

Let R be a DVR with field K, let A consist of n distinct addresses in R, and suppose the same reports pass every b-site chart, 1≤b<n. Write r=n−b and P_U(T)=product_(u in U)(T-u). The compatible-report quotient modulo global integral reports is canonically given by the following dual after selecting a reference chart:

    Hom_R( R[T]/I_r(A), K/R ),
    I_r(A) = ( P_U(T) : U⊂A, |U|=r ).

The module inside the dual is independent of the choice of reference chart, and its Smith list is the full clearing budget of this local interpolation problem. The particular element in the dual depends on the marked reports.

## Use the reference chart once

Choose S0 of size b, put T0=A\S0, and write C=P_S0 and Q=P_T0. Subtracting the integral remainder on S0 from the full rational interpolant writes its remaining class as Cq, with deg q<r. Global integrality is equivalent to q being integral, by monicity of C. For another chart S put I=S0\S and J=S\S0, so |I|=|J| and J⊂T0. Common-root cancellation gives the exact condition

    P_I q mod P_J has integral coefficients.

Indeed the full remainder is the common monic factor P_(S0∩S) times that exclusive remainder. Multiplication by the common factor reflects integrality as well as preserving it, by division by a monic polynomial. No assumption of a disjoint chart family is used.

On B=R[T]/Q the pairing given by the top coefficient of a product reduced mod Q is perfect: in the monomial basis it is anti-triangular with anti-diagonal ones. It identifies (B⊗K)/B with Hom_R(B,K/R). Use the same pairing in the exclusive ring R[T]/P_J. Then the exclusive remainder above is integral iff the functional attached to q vanishes on

    (Q/P_J) P_I · B.

For the pairing identity, reduce q P_I g modulo P_J first and multiply its remainder by the monic Q/P_J. This is its remainder mod Q, and the top coefficient is unchanged, exactly as required. The expression (Q/P_J)P_I is just P_(A\S). As S ranges over all b-charts these are precisely all r-root products; the reference case contributes Q itself. The common annihilator is therefore Hom_R(B/(P_(A\S) for all S),K/R), which is the displayed formula. Every such class gives integral remainders on every chart and hence integral values at every mark. Conversely it vanishes precisely when the single interpolant is integral.

## Residue and higher-digit consequences

Modulo p the gcd of all r-root products is product_c(T-c)^max(n_c-b,0): to minimize the count from residue cluster c, select as many omitted roots as possible outside that cluster. This recovers the exact first-digit rank from the cluster theorem using an unordered polynomial ideal. For r=1 the generators are all T-a, giving the common-difference ideal and the one cyclic factor. For r=2 the same presentation must reproduce the [two-deletion closed Smith law](https://github.com/eliottcassidy2000/math/commit/d9ecd98803f8524621ec9af34cc6db71e990fc81), with at most two coefficient directions. For disjoint equal-size blocks this method restricts to the chosen generators instead of silently assuming all subsets were tested.

The worst clearing multiplier is the least d with d∈I_r(A)∩R, since multiplication by a scalar is zero on the quotient iff it kills the class of 1. An individual report class can clear sooner; it uses its own functional order. This connects the [primitive polynomial remainder compression](https://github.com/eliottcassidy2000/math/commit/084fe644370fd8cc2e530d2243d701eec0bfe2c1) to the [single-lift height budget](https://github.com/eliottcassidy2000/math/commit/f62cc40e35c425f81157e47024ffd51cb81a7cc1): the scalar is a membership test in one gcd ideal, not a product of pairwise resultants. This is local interpolation rather than an arithmetic Frobenius construction.
