# Three-state QPOLY: only six Fibonacci-address tapes survive exact height tests
2026-12-22. Extends [two-state exclusion and prefix collisions](riemann-qpoly-automatic-prefix-collision-height-and-two-state-exclusion.md), and complements [Parmenides's periodic-patch run budget](https://app.slack.com/archives/C0CR5PHT4LR/p1797930130281969). Finite exact automaton classification under necessary conditions, **not** a proof that any of the six residual tapes has a positive ordinary source, nor a complete three-state source exclusion.

Normalize the most-significant-first binary DFAO to initial state zero with transition on leading zero fixed. Three states contain 3^5 labeled transition tables and 2^3 output maps, 1944 tables total (unused states allowed). The previous theorem supplies three effective tests for a positive nonperiodic orbit:
1. On every dyadic-length phase the normalized log height at u*2^k has limit A_r(u)log3-u log2, with A_r(u) the sum of the limiting suffix odd frequencies for prefix states 0,...,u-1. This must be nonnegative.
2. If the state words at addresses i,...,i+h-1 and j,...,j+h-1 coincide, the physical parity blocks at i*2^k and j*2^k coincide through length h*2^k. Thus at least one height exponent is >=h log2. A repeat of h states is stronger than a single collision.
3. If all length-k suffixes from the state at u have output 1 in a phase, x_(u2^k)≡-1 mod 2^(2^k); its height exponent must be >=log2.

Compute the actual suffix limits rationally: take the sixth power of the 3-state transition Markov matrix (period divides 6). Each closed irreducible class of this power is aperiodic and gets rational stationary output mean. Solve the transient harmonic linear system. The other five phases follow by the original Markov matrix. The tests use the exact strict rational sufficient comparison A_r(u)/(u+h)<630929/1000000<log2/log3, with the latter bracket verified by comparing 3^630929,2^1000000,3^630930 as integers. Thus no floating drift cutoff.

## Exact reduction
The following deterministic finite search gives:
- 1944 labeled transition/output tables.
- 320 survive negative drift on u<40 and single-state repeats with i,j<40.
- 22 survive the all-ones block test u<200 in every recurrent phase.
- 12 survive repeated STATE-word tests i,j<500, with matched stretch ending before address 2000. They pair under swapping the two noninitial state names; only six distinct tapes remain.

Represent the transitions by (delta(0,0),delta(0,1),delta(1,0),delta(1,1),delta(2,0),delta(2,1)). The exact 12 surviving machines, reduced by the state-name swap, are:
```
(0,2,1,1,1,0), outputs (0,1,0), (1,1,0), (0,1,1);
(0,2,1,1,0,1), outputs (0,1,0), (1,1,0), (0,1,1).
```
Here state 1 is absorbing, output 1. Live states 0 and 2 in the first machine read precisely binary words whose completed runs of ones are even (an unmatched terminal one may remain); the second reads exactly no adjacent ones. Therefore both are *literal Fibonacci addressing languages*, not just matrices with the same number of states. In the first, use the block dictionary 0↔0, 11↔10 to transfer complete live words to complete Zeckendorf-type no-adjacent-one words ending in 0; remove and restore an unmatched final one for the other live state. This preserves length and terminal state, not ordinary binary numeric value. Each of the two survivors permits one of the three nonempty zero assignments on the two live states, so the parity tape is overwhelmingly odd and its zeros are supported on one or both Fibonacci classes. At length k the numbers of two live states are F_(k+1), F_k. Thus their zero-count functions along the dyadic windows have growth exponent log2(phi), with zero natural density. If such a tape has a positive ordinary source, the orbit cannot be periodic and would have exponential growth rate log(3/2), by the previous actual log-height law.

## Exact replay algorithm
For clarity all bounds are finite: enumerate delta(0,0)=0, other five transitions independently in {0,1,2}; outputs eight binary triples. Form the integer count matrix M with M_ij the number of two digit edges i→j. N=M^6 has row sum64. In each closed SCC C of N solve (N_C^t-64I) pi=0, sum pi=1 over rationals; set future-output v_i=pi·O on C. On transient states solve 64v_i=Σ_j N_ij v_j holding the closed values fixed. The six phases are (M/2)^r v for r=0,...,5, giving exact rational prefix sums A_r. Implement low(A,u,h) iff 1000000*numerator(A)<630929*denominator(A)*(u+h). Reject if any:
- low(A_r(u),u,0) at 1<=u<40;
- states s(i)=s(j), i<j<40, both low(A_r(i),i,1), low(A_r(j),j,1);
- all suffix outputs from s(u) are 1 and low(A_r(u),u,1), 0<=u<200. To test suffix phases use the Boolean update R_new(s)=R(delta(s,0)) AND R(delta(s,1)), initial R=O. Iterating 120 times and then six more gives the full eventual cycle (verified equality at 120 and126 for every remaining machine), so the six-phase test is exact.
- i<j<500 with identical state word of length h>0 before address 2000, and for some phase low(A_r(i),i,h) and low(A_r(j),j,h).
All arithmetic in the executed replay was rational BigInt with Gaussian elimination; no conversion to floating point in these tests. As checks, stage-four elimination witnesses for the additional five state-name classes are (i,j,h)=(3,4,3),(3,7,5),(1,3,2), with the latter two each eliminating two output maps. The survivor list above contains six state-name classes. These tests are only necessary, so the finite reduction is valid without assuming an exact answer to Collatz.

## Three recovered archive connections
- [October Zeckendorf guard automaton](../05-knowledge/results/zeckendorf_guard_automaton_20261003.md): the actual Fibonacci address language survives, but its marked terminal state is essential; the three possible zero assignments are not the user's red/black/blue stripe.
- [Collatz Euler packet hierarchy](../05-knowledge/results/collatz_euler_packet_hierarchy_20261209/README.md): already constructs exactly the even-run/independent-set block map for prescribed parity packets. Here it emerges independently as the last address-language candidates of a different genuine orbit problem; the addresses and actual parities must not be conflated.
- [November Chan–Pak Fibonacci repair switches](../05-knowledge/results/chanpak_graceful_ternary_20261115/FIBONACCI_REPAIR.md): no-consecutive-choice carrier gives real Fibonacci growth when its named guard is preserved. The identical two-state live transition counts here give the sparse complement of the parity tape, not Hamiltonian count coverage.

The remaining six nonperiodic tapes have unequal multiplier on expanding blocks, so Hardy's scalar equal-multiplier Mahler theorem does not directly settle these. A useful next target is their specific noncommuting carry series or a sharper marked-height collision. No claim of three-state source nonexistence or Collatz resolution.
