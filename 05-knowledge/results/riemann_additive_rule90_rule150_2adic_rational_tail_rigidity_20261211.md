# The additive Rule 30 controls have exact 2-adic tail rigidity

For the one-sided moving single-seed register, Rule 90 multiplies by P=1+z² and Rule 150 by P=1+z+z². Rule 210 on this seed agrees with Rule 90 on the even slots (the odd slots stay zero, and the nonlinear term reduces to the two-step shift). The polynomial formalism is classical; see [Martin–Odlyzko–Wolfram, Algebraic Properties of Cellular Automata](https://content.wolfram.com/sw-publications/2020/07/algebraic-properties-cellular-automata.pdf).

The additive controls admit a stronger exact separation than the known backwards-integer period law for the nonlinear Rule 30 register:

* A Rule-90 or Rule-150 2-adic phase has eventually periodic spatial bits **exactly** at ordinary integer times, positive or negative.
* Its spatial support is finite **exactly** at nonnegative integer times.
* Two distinct 2-adic phases can agree on an eventual spatial tail **only** if both have finite support. In fact any finite sum of distinct phase words that is rational uses only rational phase words.

Thus noninteger 2-adic phases cannot be mistaken for eventually periodic physical traces in the additive controls. The argument does not treat the nonlinear Rule 30 clock.

## Powers, factor valuations, and the parity splitter

For a nonconstant P in F_2[z] with constant term one and t in Z_2, define the phase R_t=P^t by the convergent product of P(z)^(2^j) over the 1 bits of t. The multiplication law follows either by finite truncation or continuity. Let g be the gcd of the irreducible-factor multiplicities of P and write P=Q^g with Q(0)=1.

R_t is rational iff gt belongs to the ordinary integers. Necessity: for every k,

    R_t = P^(t mod 2^k) (P^((t−(t mod 2^k))/2^k))^(2^k).

When R_t is rational, the last factor is rational with exponents divisible by 2^k, so it is the 2^k-th power of a rational function. For one step this follows from F_2(z)=F_2(z²) ⊕ z F_2(z²): a rational function with only even series coefficients is in the first summand, and in F_2(z²) its root is rational. Iterate. For any irreducible f of P with multiplicity m_f, the displayed identity gives val_f(R_t)≡m_f t mod 2^k for all k, hence m_f t is an ordinary integer. Bézout then gives gt in Z. Conversely if gt=m in Z, the phase is Q^m, by continuity and the multiplication law. It is polynomial iff m>=0. Rational finite-field power series are precisely eventually periodic coefficient strings, by the finite-state recurrence for a rational denominator and the geometric-series formula for a repeating block. For Rule 90, g=2, so gt in Z iff t in Z; for Rule 150, g=1.

For the finite-sum claim remove the common power of 2 from the factor multiplicities, replacing P by a polynomial P_0 with P_0' nonzero and multiplying all time exponents by that power of 2. In this new clock, separate the even phases from the odd phases. A sum of phase words has the form

    S = A² + P_0 B²,       S' = P_0' B²,

where A and B are sums on the half-sized time arguments. If S is rational, then so are B² and A², hence A and B by the rational square-root observation. Iterate down the binary time tree. A finite set of distinct phases is separated at some finite binary depth; thus each resulting singleton is rational and so was its original phase word. If the original sum was polynomial, no negative rational phase can occur: at an irreducible factor of Q the largest pole order, supplied by the smallest m, is unique and cannot cancel. This strengthens the eventual-tail claim to finite sums.

## Exact backward periods

For t=−n with n>=1, let L be the least period of the spatial sequence. The reduced denominator P^n must divide 1−z^L; this is also sufficient for pure periodicity, since multiplying the rational function by 1−z^L gives a polynomial of degree less than L. Over F_2 the factor multiplicities of z^L−1 are all 2^(v_2(L)), and the odd part of L must be a multiple of the orders of all roots of P. Therefore

    Rule 90 (and seed Rule 210): L=2^ceil(log_2(2n)),
    Rule 150:                   L=3*2^ceil(log_2 n).

The odd period 3 in Rule 150 is supplied by the order of a root of z²+z+1. It is a concrete linear analogue of the odd factor reported in the nonlinear backward clock, not evidence that their phases coincide. The forward pivot position is also exact: val_z(R_(t+2^j)−R_t)=2^j val_z(P−1), giving indices 2^(j+1) and 2^j for Rules 90 and 150 respectively.

In any seam argument with the entire left wing fixed, a recurrent pair for the right-control clock would imply equality of its two spatial tails. The theorem then pins every recurrent pair whose source time is noninteger, and also prevents a negative-time tail from being matched to another phase. In the remaining polynomial case the maximal occupied index distinguishes the original integer times as soon as that index lies in the observed tail. This is a statement for the linear clocks; the nonlinear seam does not have the parity-split identity used here.
