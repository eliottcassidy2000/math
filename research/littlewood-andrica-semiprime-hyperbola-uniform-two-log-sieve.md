# Andrica semiprime guard hyperbola: uniform two-log bound across mesoscopic scales

2026-12-23. Complement to [the curved triprime annulus](https://github.com/eliottcassidy2000/math/commit/5ad9a14c8205be42feace5c212a0c210b897823d). The needed two-factor witness count can be bounded without assuming a short-interval prime number theorem. This removes all comparable-factor semiprimes from a dense guard supply, and gives a quantitative bound for unbalanced subpower bands.

## Theorem

Let P=T^2, K>0 fixed, 0<delta<1/3. Uniformly for T^(2/3+delta)<=U<=T, the number of ordered pairs of primes (p,q) with

    U <= p <= 2U,     P < pq <= P+K T

is O_{K,delta}(T/log²T). The same holds if the p-range is any subinterval of [U,2U]. Consequently, for any T^(2/3+delta)<=V<=T, the number of semiprimes in this window with *smaller* prime factor in [V,T] is

    O_{K,delta}( T(1+log(T/V))/log²T).

In particular V=T exp(-o(log T)) gives o(T/log T), and V=T exp(-sqrt(log T)) gives O(T/log^(3/2)T). Words sharing a common factor are not assumed independent. This is an upper bound on actual prime factors, not on all divisor pairs.

## 1. Modulus-uniform hyperbola discrepancy

Let A be the real planar region on p in [U,2U] between q=P/p and q=(P+K T)/p. Its area X=K T log 2; restriction to a subinterval gives at most this area. Fix a congruence pair mod d, p=dn+a, q=dm+b, and set
    f_B(n)=B/[d(dn+a)]-b/d, B in {P,P+K T}.
Then the number of lattice points in that class is exactly the sum of floor(f_(P+KT))-floor(f_P) over the permitted integer n. Half-open endpoints can be used; including either vertical endpoint changes the count by O(1+T/(Ud)), harmless below. The sum of differences f_(P+KT)-f_P is X/d² with error O(T/(Ud)) by monotonicity and a one-dimensional integral comparison. It remains to estimate the centered sawtooth sums at each hyperbola.

The second derivative satisfies f_B''(n) asymp d T²/U³ over this interval. The [Graham--Kolesnik second derivative estimate](https://doi.org/10.1017/CBO9780511661976) gives for h>=1

    |sum_n exp(2π i h f_B(n))|
      << 1 + T sqrt(h)/(sqrt(Ud)) + U^(3/2)/(T sqrt(dh)).

Apply the Erdős--Turán discrepancy inequality to fractional parts and integrate the interval discrepancy to bound the mean centered sawtooth error:
    << (U/d+1)/H
       + (T/sqrt(Ud)) sqrt(H)
       + U^(3/2)/(T sqrt(d)) + log(2H).
Choose H=floor(U/(T^(2/3)d^(1/3))) for moduli where this is >=2. Take d<=Z² with Z=T^eta, eta=min(delta/10,1/100); the choice is permitted for large T. The first two terms are O(T^(2/3)d^(-2/3)), and the third is O(sqrt(T/d)) which is no larger at these moduli. The logarithm and the integral error are absorbed as well. Thus uniformly in a,b,
    count = X/d² + O(T^(2/3)d^(-2/3)+1).
All estimates also hold for any shorter contiguous p interval (use the same upper bound for number of n and derivative ratio).

A crucial feature is that the leading discrepancy is independent of U throughout this large-factor range, even though the hyperbola's slope and interval length vary substantially.

## 2. Two-line Selberg sieve

For prime ell exclude p q=0 mod ell: exactly 2ell-1 residue pairs out of ell². For squarefree d this multiplicative density is g(d), and CRT yields remainder
    |r_d| << 2^omega(d)(T^(2/3)d^(1/3)+d).
Use the same Selberg quadratic upper sieve as [the central triple theorem](https://github.com/eliottcassidy2000/math/commit/4c0090d776b330751bf5d699a541002bb2749724), now dimension two (g(ell)=2/ell+O(ell^-2)). Its denominator is >>log²Z, hence main term O(X/log²Z). The absolute weights are <=1. Summed remainders for d=lcm(d1,d2)<=Z² are
    O(T^(2/3) Z^(8/3+o(1)) + Z^(4+o(1))),
which is o(T/log²T) with the chosen eta. Every actual factor is >Z since p>=U and q>P/(2U)>=T/2. This proves the dyadic estimate. Cover the restricted smaller-factor range by O(1+log(T/V)) dyadic intervals to obtain the remaining assertions. Products with p=q are already included.

## 3. Where this does and does not push Andrica

Andrica asks for a prime before the interval endpoint (sqrt p+1)^2. The natural width is 2sqrt p+1, inside the K T model for fixed K>2 and large T. If one is trying to prove the existence of a prime by ruling out composite guards among a rough survivor population of order T/log T, this theorem rules out a supply of that order coming only from semiprimes whose factors have subpower ratio. It does NOT provide the necessary lower bound on the rough survivors, nor rule out semiprimes on a positive-width logarithmic range of factor exponents. Those supply an O(T/log T) upper bound after summing O(log T) bins; a sharper cancellation or an independent parity-breaking input would still be needed. Below U=T^(2/3) the second-derivative cutoff H may drop below one, so this particular geometric argument ceases to give a nontrivial uniform bound.

## Archive crosswalk

* [One-eighth multiplication table wedge](https://github.com/eliottcassidy2000/math/blob/b5b09a744ed4a02ee4768b15fcf8f325923ffc1a/05-knowledge/results/micro_macro_descent_atlas_20261205/THE-EIGHTH-WEDGE-AND-THE-CUBIC-COLLATZ-COORDINATE.md): the product hyperbola is an actual short-window boundary on the multiplication board, not just a graph of residues.
* [Eisenstein norm shell contact](https://github.com/eliottcassidy2000/math/blob/main/01-canon/theorems/THM-4285-universal-two-eisenstein-norm-shell-and-exact-contact-trichotomy.md): contrasted with the three-factor curved A2 annulus, two-factor slices use 1D reciprocal curvature, with the same T^(2/3) discrepancy barrier.
* [S253 hexagonal covering-min](https://github.com/eliottcassidy2000/math/blob/main/07-reflections/the-covering-min-is-a-slow-fast-balance-in-the-hexagonal-lattice-opus-S253.md): a fast/slow balance determines the cutoff of a geometric count; here H is explicitly optimized and the cutoff is analytic, not a conjectural relation to Collatz.
* The [scalar recycling result](https://github.com/eliottcassidy2000/math/commit/6275a07c0087ad391df60c8febcbc4fddcb06359) likewise distinguishes named residues from a count of slots. The sieve retains the physical congruence class of every witness.

No Andrica, Cramér or other global conjecture is claimed.
