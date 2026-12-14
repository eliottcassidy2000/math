# Three cubes attain the maximal dyadic denominator in every prime bank

**Exact.** Split any t≥2 sheet primes into two nonempty groups I,J with prime products U,V. In units H=2^(t−1)UV there exists a discrepancy of minimum cost

    1 + U + V − 1/2^(t−1).

Thus [Euler's quarter-denominator construction](https://github.com/eliottcassidy2000/math/blob/e1642a6dd7aba3a68e06b068203989611121a0fd/research/mixed_prime_quarter_cost_three_axis_trade_20261214.md) generalizes to the largest possible denominator in every bank. For the best upper bound from this family minimize U+V over bipartitions. We do not claim a first occurrence except for [two sheets](https://github.com/eliottcassidy2000/math/blob/681b107ecb2343904049cc3d48970b3c49cabc58/research/mixed_prime_all_two_sheet_first_fraction_20261214.md).

## Proof

Let B(x)=(-1)^sum x on {0,1}^t and zero elsewhere. Let S_I shift all I coordinates up one, and similarly S_J. Take the prime-free block b=1 and

    A = −B + (−1)^|I| U S_I B + (−1)^|J| V S_J B.

Each term has zero line sums, and the shifted term is divisible by every sheet prime whose high level it touches, also simultaneously. Use the [exact prefix norm](https://github.com/eliottcassidy2000/math/blob/2a81371237324e1d6fa82df80b324b6c36b2b44f/research/mixed_prime_collision_finite_quotient_third_threshold_20261214.md). At each site one cube on its own pays the absolute magnitude of its entry in every direction, and zero off its support, since every line uses two adjacent sites. Therefore so does a single active cube. If exactly two cubes meet, they are B and one moved cube. Along any direction of that move their contributions occupy opposite sides of the site, one incoming and the other outgoing. That direction collects their entire absolute sum, achieving the triangle-inequality upper bound.

The two moved cubes meet only at the all-ones corner. There the moved terms have the same sign, and the unmoved term has the opposite sign. In each I-direction the two prefix magnitudes are U and V−1; in each J-direction they are V and U−1. Thus the corner pays U+V−1, exactly two below the sum of the separate costs. Every other site paid the full separate sum. The numerator of the normalized cost is consequently 2^t(1+U+V)−2.

At every site the two-prefix norm in any direction has the parity of the signed entry, and so does the maximum. Globally the signed mass is zero. The numerator is therefore always even; our construction makes it 2 mod 4, attaining the maximal denominator. For t=3 with I={2,3}, J={5} this is Euler's 47/4. For t=2 it gives precisely p+q+1/2.

## Archive transfers

- [Knight-torus CRT factors](https://github.com/eliottcassidy2000/math/blob/eb2ef272f58769e56e46363ae4b3f1c4391fa0e0/04-computation/experiments/sixseven_20261006_structure.py) keep the axes distinct before projecting: here the partition shows which direction collects both terms at every ordinary overlap.
- [Gilbreath's metric sidecar](https://github.com/eliottcassidy2000/math/blob/eb2ef272f58769e56e46363ae4b3f1c4391fa0e0/05-knowledge/results/forest_20260926_gilbreath.md) distinguishes signs from exact metric costs: the shared corner is read with both registered prefixes, not merely its signed entry.
- [Fibonacci normal forms](https://github.com/eliottcassidy2000/math/blob/eb2ef272f58769e56e46363ae4b3f1c4391fa0e0/04-computation/fibonacci_additive_basis_farey_bridge_codex_s169.py) motivated finding a short signed construction (three cubes, regardless of dimension); no Fibonacci identity is used in the cost proof.
