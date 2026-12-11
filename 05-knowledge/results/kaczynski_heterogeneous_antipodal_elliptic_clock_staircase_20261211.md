# Heterogeneous antipodal elliptic clocks: max for charts, sum for palette states

Euler's equal-exponent staircase and Gauss's even-orbit criterion extend to arbitrary mixtures of exponents. The difference is structural: binary coordinate cycles reuse smaller exact-period sign words, but abstract palette states of different exact periods cannot be reused.

Let E:y²=x³−x over F_(p²), p≡3 mod 4, so Frobenius is the scalar −p, as in [Gauss's antipodal calculation](https://github.com/eliottcassidy2000/math/blob/5c0c75b5cf50c0e27150e765dd39e9022fa6ad4f/05-knowledge/results/gauss_antipodal_frobenius_even_palette_fermat_split_20261211.md). Use any nonempty finite bank of distinct odd torsion primes ell≠p at arbitrary positive depths. Prescribe that −p modulo ell has exact order 2^a_ell, allowing a_ell=0. Any such prescription compatible with 2^a_ell|(ell−1) is possible by the Chinese remainder theorem and Dirichlet. After extension e, put b_ell=max(0,a_ell−v_2(e)), and let B=max b_ell. Call ell **bad** if v_2(ord_ell(2))≠1.

The minimal number of binary coordinates is
\[
 2^B\,\bigl(1+\mathbf1_{\exists\,\mathrm{bad}\ \ell\ \mathrm{with}\ b_\ell\le1}\bigr).
\]
For the abstract palette with equivariant fixed-point-free reversal, each represented b≥2 costs exactly 2^b **once**; each represented b=0 or 1 costs exactly two states if all primes in that class are good, four otherwise. Add these costs over the represented b. These formulas include B=0; no positive depth changes either answer.

## The prime-level tests

Write A for Frobenius after extension and D for doubling. At a prime with b≥1, every nonzero A-orbit has length 2^b and its halfway return is the negative direction. Equivariance forces the state to have exact period 2^b under its palette permutation: its period divides 2^b but does not divide 2^(b−1). At b=0 all such states must be fixed. This separates the costs of abstract palettes by exact period. For b≥2 a single 2^b-cycle with antipodal reversal works. On a joint orbit, if D closes inside the A-orbit, it is a nonzero shift and moves every such state. Otherwise choose colors on the chain of successive D-cosets; at the last position forbid both the previous color and the transported first color. At least three choices suffice. Reversal causes no additional test since it is A's halfway shift.

For b=1, two antipodal states can work precisely if doubling along its orbit can flip the state without contradicting the A-step. If the order M of 2 is odd, flipping fails on return. If M is even then D^(M/2) is negation=A; hence the half length must be odd. Conversely when v_2(M)=1, the 2-primary parts of A and D agree, so the character sending both to the flip on their scalar group is well-defined, and the direction orbits can be colored by that character. If the two-state test fails, two antipodal 2-cycles still suffice by the same chain argument. At b=0 the same doubling/negation condition holds with A fixed; four fixed states in two reversal pairs always suffice. On an ordinary D-cycle, greedily use at least three colors. If negation lies halfway inside that cycle, color a half-cycle and extend by reversal, forbidding both the previous color and the reverse of the first at the final seam. In half length one reversal itself supplies the inequality.

## Shared binary coordinates and higher depths

If B≥1, the sector at maximum depth forces **every coordinate cycle** to have length divisible by 2^B: on a cycle the half-shift by 2^(B−1) must complement, so its order on coordinate positions must be even. One cycle of length 2^B has, at b≥1, exactly 2^(2^(b−1)) compatible sign words (repeat a word of length 2^b with complementary halves); at b=0 it has two constant words. They have exactly the periods demanded above. Thus one large cycle serves all high classes, while any bad low class forces a second cycle. Two identical large cycles supply the required four low states and suffice. For B=0 use one or two fixed coordinates.

The reduction to prime-level testing uses a single equivariant selector, not a separate coloring of every mixed orbit. Order the torsion primes and select the first nonzero primary component of a direction. If that component has order ell^k, multiply it by ell^(k−1) to reach a nonzero prime-level direction. The selector and exponent are unchanged by A, D and negation, so the chosen prime-level coloring pulls back simultaneously for all three maps. Pure prime directions give the lower bounds. This argument also shows why mixed torsion imposes no further constraint in direct-product models in which only inequality under D is required.

## Explicit staircase

Take torsion primes (3,5,17,41) and p=81343. Trial division verifies primality; p is 3 modulo 4, −p is 2 modulo the first three torsion primes and 1 modulo 41. Thus (a_ell)=(1,2,3,0), while the doubling 2-parts have exponents (1,2,3,2); for the last, 2^10=-1 mod 41 and 2^4≠1. This yields:

| v2(e) | Binary charts | Abstract states |
|---:|---:|---:|
| 0 | 16 | 18 |
| 1 | 8 | 12 |
| 2 | 4 | 8 |
| ≥3 | 2 | 4 |

These are finite elliptic direction-transport minima, not an exclusion of further Fermat primes or a global shtuka construction.
