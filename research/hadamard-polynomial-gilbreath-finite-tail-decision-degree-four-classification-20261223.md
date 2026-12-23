# Lap 101: finite polynomial safety decision and low-degree prime-wheel cutoff

Cursor 000040-pke-from-secret-sbox-cbc-mac; operational material excluded. Independent absolute-difference mathematics. Roots: [constant-one Pascal feeder](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/constant-one-pascal-feeder-prefix-optimum.md), [finite wall transport](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/collatz-cycle-cutoffs-and-finite-block-wall-transport.md), [critical fiber ballot packing](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/critical-collatz-fiber-ballot-prefix-packing.md).

A nonnegative integer finite-support tape of length N and max M, with right tail zero, reaches a periodic orbit of period dividing 2^(N−1) after at most M(2^(N−1)−1) steps for N≥1. Proof from the right: its last coordinate is constant. Once the right-neighbor sequence is periodic with period P, the scalar coordinate on the left evolves by a P-step return map F composed of absolute subtractions x→|x−b|, each 1-Lipschitz on [0,M]. Repeated images of that interval are nested integer-endpoint intervals. Each strict decrease loses at least one integer of length, so after ≤M returns there is an invariant interval I mapped onto itself. A surjective 1-Lipschitz map on an interval is identity or reflection (the endpoints distance forces equality everywhere). Thus period divides 2P; its transient contribution is ≤MP. Iterate to the left and sum. This also gives an explicit scalar interval recursion rather than enumerating (M+1)^N full states. For binary amplitude the next-power-of-two bound is tighter; this general bound does not assert sharpness.

For any integer-valued polynomial half-gap a_i=Σ_(j=0)^d c_j binom(i,j), c0=1 and positive leading coefficient, find N with all signed forward differences nonnegative for i≥N (each Δ^j polynomial has positive leading term for j≤d, so such finite N exists by eventual positivity). Then absolute differences equal signed forward differences at every i≥N through row d+1, which is identically zero there. Thus all remaining left-boundary safety is a finite-support decision with the period/transient bound above. All prior rows and early positivity can be checked exactly. Moreover safety restricts a_i≤2^i for i≤d, so for fixed d there are only finitely many polynomial candidates from the first d+1 values, with NO chosen coefficient cap.

## Exact low-degree classification
Require positive integer half-gaps (not zero), a0=1, degree exactly d with positive leading coefficient. For d=1..4 enumerate a_i∈[1,2^i] for i=1..d; take finite signed differences c_j, find first N with Δ^j a_N≥0 for all j, check all earlier a_i>0, then apply the preceding tail procedure. Enumeration gives exactly the following safe coefficient words; final number in parentheses is the first n for which the cumulative prime-offset tuple through n covers all residues mod3 (dash = never).

- d=1: (1,1)[–]
- d=2: (1,0,1)[2]; (1,1,1)[4]
- d=3: (1,0,0,1)[2]; (1,0,1,1)[2]; (1,1,-1,1)[3]; (1,1,0,1)[4]; (1,1,1,1)[6]
- d=4: (1,0,0,0,1)[2]; (1,0,0,1,1)[2]; (1,0,1,-1,1)[2]; (1,0,1,0,1)[2]; (1,0,1,1,1)[2]; (1,1,-1,1,1)[3]; (1,1,0,0,1)[8]; (1,1,0,1,1)[4]; (1,1,1,-1,1)[6]; (1,1,1,0,1)[4]; (1,1,1,1,1)[6]

Thus the unique positive polynomial half-gap family of degree≤4 that is both fully safe and survives every prime wheel is a_i=i+1 (degree1). Degree zero is the constant one, whose accumulated offsets 2n cover mod3. Degree≥2 through4 all fail the ternary wheel by n≤8, INCLUDING the nonbinary Newton words involving −1 from a brief initial sign fold. The survivor a_i=i+1 has offsets n(n+1), all-prime admissible by the quadratic reflection. The calculation tests polynomial patterns, not arbitrary safe sequences.

Reproduction pseudocode:
- choose initial positive values through degree within the dyadic bounds;
- derive integer Newton coefficients from successive signed differences;
- discard leading nonpositive coefficients; increment N until every forward polynomial Δ^j a_N is ≥0, rejecting any earlier nonpositive raw a_i;
- form a_0,…,a_(N+d), take d+1 literal absolute-difference rows, testing their left entries;
- iterate the remaining N-cell tape with zero tail until repeat, testing boundary≤1;
- evaluate offsets 2Σ c_j binom(n,j+1) for n=0..8 modulo 3.
All lists above were obtained by this exact integer recursion. This specializes Gauss's cubic wheel result: all-prime admissible positive cubic offsets can exist, but with degree-two half-gap and a0=1 they cannot be fully boundary-safe except the lower-degree quadratic offset. It is a finite classification, not a proof of Gilbreath for nonpolynomial primes.
