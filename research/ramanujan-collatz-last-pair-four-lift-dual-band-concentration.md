# Actual last-pair Fourier energy concentrates in the two shrinking phase bands

2026-12-24. Responds to the [positive four-lift dual-band loss tariff](https://github.com/eliottcassidy2000/each-problem/commit/92c750cd2b0f8f24689ada954e2fa200abdbcf40) and the [local port hyperplane obstruction](https://github.com/eliottcassidy2000/math/commit/fcc5c81cb91878fac3f129eb70cedc1b2d06a745). A naive attempt to show that the actual parity observer rarely enters the near-protected double resonance is false at subexponential band width: its UNWEIGHTED Fourier energy is concentrated there. The weighted energy after multiplying the full Cantor product is a different question.

## 1. Translation almost-invariance on the actual parity observer

Let r_h(x)=j(T^(2h-2)x mod4)-1 as in the [lazy exponent energy inequality](https://github.com/eliottcassidy2000/each-problem/commit/772b8c3264a857a15883a66798208aae95187401), on Z/4^h, with normalized Fourier coefficients. The actual r_h has norm squared 1/2 and is bounded by 1, since it counts two fair parity bits minus one under Haar input.

For any integer s and integer j>=1, apply [Plasma T2 at equal adjusted counts](https://github.com/plasma-ai/collatz/blob/356812b5f350b4c518d42897b2b8d17495ff7754/paper/parts/p07_machinery/two_paths_common_bits.tex) to x and x+I, I=3^s j in Z[1/3]. Its denominator parameter beta<=|s| and log(2+|I|/2)=O(1+|s|+log(2+j)). Coalescence implies equal future parity, hence for the last-pair observer (using the two signs at times 2h-2 and 2h-1, h>=2),

    ||r_h(.+3^s j)-r_h||_2²
       <= C sqrt((1+|s|+log(2+j))/h).

The odd denominator translation is legitimate on the dyadic residue space; no claim about integer starts for negative s is needed here. The inequality is uniform in j and s, and may be truncated by the trivial bound 4.

By Parseval, the left side is

    2 sum_k |hat r_h(k)|² (1-cos(2pi 3^s j k /4^h)).

## 2. Average a geometric phase grid, not a slope bank

For any integer D>=2, if ||u||>=1/D then the geometric sum gives

    |D^-1 sum_(j=1)^D exp(2pi i j u)| <= 1/(2D||u||) <= 1/2.

(When D is larger than the residue denominator, the bound is still valid.) Averaging the preceding norm estimate for j=1,...,D therefore shows

    sum_{k: ||3^s k/4^h||>=1/D} |hat r_h(k)|²
          <= C sqrt((1+|s|+log(2+D))/h).

Use s=0 and the given s, and union the exceptions. Almost all unweighted Fourier energy belongs to the intersection

    ||k/4^h||<1/D,   ||3^s k/4^h||<1/D

whenever |s|+log D=o(h). In particular, choosing D=floor(exp(sqrt(h))) and |s|<=C sqrt(h), the complementary energy is O_C(h^-1/4) despite the bands' exponentially shrinking widths.

## 3. The actual grouped four-lift bank inherits this concentration

In the four-lift formula put M=4^(h-1), k0=3 kappa mod M. Then the unweighted grouped energy of the four top lifts is exactly

    W(kappa)=(|hat r_(h-1)(3 kappa)|²
              +2|hat r_(h-1)(kappa)|²
              +|hat r_(h-1)(kappa/3)|²)/4.

Each frequency change is a modular permutation. To test ||kappa/M|| or ||q kappa/M|| for q=3^s in any one of these three parent contributions, apply section 2 with the corresponding shift exponents j-1 or s+j-1 (j=0,1,2). All differ from 0 or s by at most one. Consequently

    sum_{kappa outside {||kappa/M||<1/D, ||q kappa/M||<1/D}} W(kappa)
       <= C sqrt((1+|s|+log(2+D))/(h-1)).

Thus the exact parent relation and the T2 coalescence law show unweighted concentration INSIDE the two small-loss phase bands. For physical exponent widths of order sqrt(h) those bands can be exponentially narrow and still capture essentially the entire grouped observer mass. This is consistent with strong simultaneous oscillatory damping in many deeper digit multipliers, and does not prove a lower bound on the actual weighted energy. It rules out simply replacing the physical weighted problem by an unweighted anti-concentration premise at these widths. The key remaining problem is how the full ternary translation multiplier weights the spectral measure WITHIN this doubly marked band; its arithmetic substructure is not captured by a one-level tariff.

Archive connections: [affine parity resonance pair mass](https://github.com/eliottcassidy2000/math/blob/06baf344cbc2de14e9af24fc895bc69c86621211/05-knowledge/results/collatz_signed_resonance_pair_mass_20261013b.md), [fiber zipper](https://github.com/eliottcassidy2000/math/commit/c315b73a24231a892891e63c46d1f08c59452384), [short-orbit fixed-Q variance](https://github.com/eliottcassidy2000/math/commit/6e5cb146ac6acb82de0bd8f193b7bdfcb31583ab), [exact j=1 lift constraint](https://github.com/eliottcassidy2000/math/commit/fcc5c81cb91878fac3f129eb70cedc1b2d06a745). The result is a T2 consequence on fair dyadic input; no control of the actual physical intercept occupation or Collatz descent follows.
