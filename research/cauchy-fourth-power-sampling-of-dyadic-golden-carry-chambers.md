# Fourth powers hit the dyadic golden carry chambers

This is a sampling result for an explicitly defined carry model. It connects the [Zeckendorf–Ferrers carry identity](../05-knowledge/results/zeckendorf_ferrers_three_carries_and_golden_norm_fibers_20261208.md), the [marked tournament cube](../05-knowledge/results/tournament_cube_zeckendorf_ferrers_packing_20261209.md), the [cyclic Fibonacci Gilbreath tape](gilbreath-cyclic-fibonacci-fiber-halving-register.md), and the [fourth-power sampling archive](../05-knowledge/results/fourth_power_budgets_20261208/IRREGULAR-MESH.md). The last archive studies different analytic observables; its prime-error conclusions are not assumed here.

## 1. Actual doubled ropes, not an assumed phase evolution

Put alpha=(sqrt(5)−1)/2 and B(N)=floor(alpha(N+1)). Let t={alpha(N+1)}, T(t)={2t}, and N_j=2^j(N+1)−1. The carry when adding the rope N_j to itself is exactly

    c_j(t)=B(2N_j)−2B(N_j)=floor(2 T^j(t)−alpha) in {−1,0,1}.

The −1 and +1 have the same binary shadow. In a length-s history, cuts occur at the dyadic wrap points j≤s−1 and at (a+alpha)/2^(j+1) for 0≤a<2^(j+1). The wrap grid on the circle has 2^(s−1) points. Irrationality shows the other grids are pairwise disjoint and disjoint from it, so the total number of open chambers is 5·2^(s−1)−2.

Write any two endpoints with common denominator 2^s, including 0 and 1 for comparison. Their difference is (u+v alpha)/2^s with |u|,|v|≤2^s. In the quadratic ring Z[alpha] the numerator times its conjugate is a nonzero integer. The conjugate has absolute value at most (1+phi)2^s, with phi=(1+sqrt(5))/2. Thus every open chamber has length at least (1+phi)^(-1)4^(-s). This proves a lower bound, not matching upper asymptotics for the shortest chamber.

## 2. The exact binary model and its tilings

The parity bit b(t)=c_0(t) mod 2 satisfies b(t+1/2)=1−b(t) off endpoints. For each y=T(t), exactly one of its two preimages contributes each bit. Change variables on the two inverse branches and iterate: each of the 2^s parity histories has measure 2^(-s), *even though its underlying signed chambers need not have equal lengths*. In particular the histories with the Zeckendorf guard (no adjacent ones) have measure F_(s+2)/2^s.

At s=3 these are precisely the five masks 000,100,010,001,101 of the marked four-vertex tournament cube. They occupy measure 5/8. The separated named chords 02,13,03 carry the three bits with the spine fixed. This labels presentations, not five nonisomorphic tournaments. For longer marked tapes one can record consecutive length-three blocks in such cubes, retaining order and name information rather than just the isomorphism class.

Now start a synthetic Gilbreath row from the parity word (or twice the word). Absolute difference on {0,1} is XOR, so the cellular automaton is D=I+S; in a sheared spacetime frame this is Rule 90. Exactly D^(2^k)=I+S^(2^k). This relates the dyadic scales while distinguishing two different operations: appending a rope carry bit versus updating the whole binary array. Every legal mask is realizable as an input to this CA, not necessarily as its output or as a block of actual prime gaps.

## 3. A growing sieve still leaves a fourth-power sample in every chamber

Let X be the number of samples, M a positive integer, 0≤a<M, and set N=(a+M n)^4 for 1≤n≤X. In addition to the root residue class a, prescribe any companion residue B(N)≡r mod M. For each dyadic carry chamber J at depth s and any fixed delta>0, all these conditions can be met, uniformly in a,r and J, for all sufficiently large X provided

    M·4^s ≤ X^(1/8−delta).

Indeed put z_n={alpha(N+1)/M}; then B(N) mod M=floor(M z_n) and t_N={M z_n}. Thus the joint phase and companion test is one interval of length |J|/M inside [r/M,(r+1)/M). Its length is ≥(1+phi)^(-1)/(M·4^s).

For completeness the discrepancy of z_n is O_epsilon(X^(-1/8+epsilon)) uniformly for M≤X^(1/8). The degree-four exponential sum at frequency h has leading coefficient h M³ alpha. Take a reduced Dirichlet approximation b/q with q≤X² and |q hM³alpha−b|≤O(X^(-2)). The quadratic norm bound |K alpha−b|≥c/K for integers K≥1 gives q≳X²/(hM³). For 1≤h≤X^(1/8), M≤X^(1/8) this is q≳X^(3/2). The reduced approximation also satisfies |hM³alpha−b/q|≤q^(-2) using Q=floor(X²). The classical quartic Weyl bound is O_epsilon(X^(1+epsilon)(1/q+1/X+q/X^4)^(1/8)), uniformly in lower coefficients, as recalled in [Brandes, Parsell, Poulias, Shakan and Vaughan, On generating functions in additive number theory II, Eq. (9.4)](https://doi.org/10.1007/s00208-020-02107-0). Apply [the Erdős–Turán discrepancy inequality, as stated by Güntürk](https://cims.nyu.edu/~gunturk/improved.pdf#page=6) up to floor(X^(1/8)) and absorb the harmonic logarithm into epsilon. The interval is longer than discrepancy if epsilon is chosen below delta. This proves the claim, with the expected count X|J|/M and uniform error O_epsilon(X^(7/8+epsilon)). The cutoff is sufficient, not proved optimal.

A concrete growing sieve example: M can be the product of the currently tested coprime moduli once the allowed root classes are put together by CRT. In that application choose an allowed class a; the theorem still accommodates every companion residue. It does *not* let one prescribe an arbitrary fourth-power residue N modulo M, or choose primes instead of unrestricted integer roots. Nor does it bound the full integer heights required for Gilbreath. It separates a testable fourth-power chamber-sampling principle from the much stronger assertion that the prime row must eventually cool at the boundary.

Sanity check: direct endpoint enumeration through s=12 gives 3, 8, 18, 38, …, 10238 chambers; summing chamber lengths by parity history verifies equal mass (floating-point checks, separate from the exact inverse-branch proof).
