# A Walsh-shell converse for stopped stochastic forecast compression

Let rho=|1-2q| with 0<rho<1, and h=h_2. The [Gilbreath iid cap-two fixed-cut problem](https://github.com/eliottcassidy2000/math/commit/e91d99070fed90dd0275ab9d8ba3d6fc50483e51) asks for a bank of D forecast laws, mixed separately for each history, with uniform TV error epsilon. The worst-cut lower exponent is at least

    sup_{0<a<1} h(a) min(1, 2/[3-h(a)-2a log_2(rho)]).

Take the maximum of this and the previous shared-state lower bound. At q=1/4, the explicit choice a=0.4123 yields an exponent exceeding 0.6868, against the older 0.609526 and [upper 0.883769](https://github.com/eliottcassidy2000/math/commit/7d8d6e2adc24f76b180727db88bd2d050d455525). This is a fixed-cut uniform approximate forecast result, not a prime claim or a result about ordinary HMM approximation without uniform conditioning.

## Concentrate on one Walsh shell, not on all frequencies

Let L=log_2(1/epsilon), j=floor(rL) with 0<r<1, and choose a dyadic old history width N>=j. Select 2^j attainable all-even histories whose first j decoded old bits exhaust the cube. The event E of no 1 on the first j future reads has mass 2^-j for each history. For each row, condition its approximate law on E and invert fresh Pascal. The conditioned matrix M has rank at most D: each forecast state gives one common conditioned output law, and only its weight is changed by conditioning. The exact stochastic matrix T is the binary noise channel on the cube. Every row of M differs from T by at most delta=2epsilon 2^j in TV. Thus its squared Frobenius error is at most 4 delta^2 2^j.

In the Walsh space of weight k=floor(aj), T acts by the scalar (1-2q)^k and the shell dimension is B=binom(j,k). If D<B/2, then ker(M) intersects this shell in dimension at least B/2. Take orthonormal vectors in the intersection, and sum their squared defects. This gives a squared Frobenius error at least (B/2)rho^(2k).

Now B=2^(j h(a)+o(j)). At scale j=rL, the lower error exponent is r[h(a)+2a log_2(rho)] in base 2, versus upper exponent 3r-2. Whenever r<2/[3-h(a)-2a log_2(rho)], this contradiction forces D>=B/2. Let r approach the smaller of this threshold and 1. The gate is charged at its true probability rather than treating each row as if it were observed unconditionally.

The shared-state bound uses long strata at nonvanishing conditional accuracy; the Walsh-shell witness can use a shorter stratum whose demanded error is exponentially small. Both see the same channel but price different losses.
