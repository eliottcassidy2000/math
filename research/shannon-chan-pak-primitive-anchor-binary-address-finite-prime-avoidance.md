# Primitive noncommuting anchor tower: exact binary address and arbitrary finite prime avoidance

2026-12-21, Shannon. This extends [the four-phase Smith law](https://github.com/eliottcassidy2000/math/blob/a80a941f795120f978025ba899ea4d4698ed4aff/research/shannon-chan-pak-anchor-chain-complete-reset-smith-four-phase.md), [Lagrange's primitive module projectors](https://github.com/eliottcassidy2000/math/blob/58bd86b6895cb181f7c454ab33dd9a8a63bb2b8f/research/lagrange-chan-pak-module-projectors-primitive-anchor-alphabet.md), and [Euler's terminal commutative return](https://github.com/eliottcassidy2000/math/blob/ca5d1530acf637136569b0cc632c751b11edbc4a/research/chan-pak-terminal-root-returns-two-register-product.md). Unlike the commuting terminal products, the following exact physical blocks are noncommuting, retain primitive integer registers, and permit a scalar decoder. The output is an explicit sparse bank, not all integers.

## 1. Break the determinant lock with a smaller gap choice

Between positive transitive gaps, use exactly nine empty gaps. The resulting two-register matrix on (A,P) is
    M_t=[[193,230],[2^t·230,2^t·274]], t>=1.
Its determinant is −18·2^t. Its rational reset never occurs. Take t positive **even**, not odd. All such M_t are congruent modulo 3 to B=[[1,2],[2,1]], of rank one and nonzero trace 2. Its image line is (1,2), on which it acts by 2. In contrast the t odd matrix is nonzero nilpotent modulo3. At 2 each M_t preserves odd A and even P, and at every p>=5 its determinant is a unit. Therefore from the physical initial positive gap t0 odd, state (1,2^t0), EVERY finite word of even t preserves gcd(A,P)=1: no prime can divide both entries. This holds for every prefix, not just at the final state.

The full count A+P is divisible by3 on the image line, but one empty successor reads y=A+2P, nonzero modulo3. This is the right terminal read: exact count y is odd and avoids every determinant prime (2 and 3). Matrices M_2,M_4 do not commute (compare upper-left terms 193²+4·230² and 193²+16·230²), so different word orders need not be collapsed as commuting terminal padding.

## 2. Exact valuation separates the scalar codes

Consider J designated positive gaps within a longer fixed schedule. At the j-th designated gap let t be either L_j or L_j+R, with L_j positive even, R positive even, and L_(j+1)>=L_j+2. Every other gap exponent is fixed and even. Output the scalar Y=A+2P after one final empty gap.

**Exact address law:** for two different words, if j is their first different designated bit, then
    v_2(Y−Y')=L_j+2.
Proof: at the first difference the incoming state agrees. Its A is odd, P even. Thus 230A+274P has valuation exactly one, and the difference between the two choices of 2^t has valuation exactly L_j (since 1−2^R is odd). Hence at that gap the difference vector is (0,δP) with v2(δP)=L_j+1. If this is the last gap, Y's valuation difference is exactly L_j+2. Otherwise at the next gap δA=230δP gains exactly one valuation, while δP' has strictly higher valuation: its common linear contribution contains the factor 2^t with t>=2 and a further even coefficient, and any new differing exponent begins at least L_j+2 and multiplies a factor of valuation one. Now δA retains valuation L_j+2 at every subsequent step, since 193 is odd and 230δP has higher valuation. The δP coordinate remains strictly higher from the same update inequality. Consequently the final Y difference is exactly as asserted. This also covers any identical baseline steps between designated ones.

Thus all 2^J words give distinct exact Hamilton counts, and the count alone recovers the binary address inductively: compare a representative continuation with arbitrary zero tail at the next site, test the bit modulo 2^(L_j+3), and proceed. This is a discrete 2-adic isometry after spacing the mark positions, not just different abstract marked states. No state reconstruction assumption or enumeration is used.

## 3. Protect against ANY finite bank of primes at the same time

Fix a finite prime set P0. Enlarge it to include 2,3. Let R be a positive even common multiple of ord_p(2) for p>=5 in P0. Pick L_j=2+jR, t either L_j or L_j+R. All these variable matrices and baseline M_2 coincide modulo every such p. Since det M_2=−72, choose a finite L common multiple of the orders of M_2 in GL_2(F_p) for those primes (one may use the lcm of the group orders, no order search needed). Set each superblock to L successive nine-zero-positive steps, using M_2 in the first L−1 and a designated variable positive gap at the last. Then the entire superblock matrix is the identity modulo every p>=5 in P0 regardless of its binary choice.

Choose t0 odd with t0+1 divisible by R, so the physical initial state (1,2^t0) has terminal y_seed=1+2^(t0+1)≡2 mod p for every p>=5 in P0. The primitive 2 and3 arguments above apply INDIVIDUALLY at every internal step; at superblock endpoints one final empty gap gives Y coprime to every prime in P0. Each realization is strong by the anchor-chain spanning-cycle construction. The two-register primitive property is global (all primes, not merely P0) because each step's only determinant primes are 2 and3.

By the address law, after J superblocks there are exactly 2^J distinct such odd counts. Every positive matrix has norm at most a fixed constant times 2^t, and the sum of the chosen exponents is O_(P0)(J²) (all fixed slots contribute O_(P0)(J)); hence every count is at most exp(C_(P0) J²). This gives at least exp(c_(P0) sqrt(log X)) distinct P0-rough Hamilton path counts below X for large X, with constructive scalar address recovery and no inherited common divisor. It is not a prime theorem: the avoided prime set is finite and fixed before the construction. Nor does its growth rate yield coverage of all odd targets.

The noncommuting primitive code is a usable positive alternative to rank-one resets: the latter preserve a scalar by forcing a divisor, whereas these blocks preserve the exact earliest differing bit and leave the register primitive.

## Archive transfers

- [2-adic Fermat rung discrepancy](https://github.com/eliottcassidy2000/math/blob/main/research/heraclitus-fermat-higher-valuation-rung-discrepancy.md): exact first-difference valuation through a power clock. Here the invariant is transported through a noncommuting matrix word.
- [Nim39 edit-mass](https://github.com/eliottcassidy2000/math/blob/main/05-knowledge/results/nim39_fraction_dynamics_20261210/EDIT-MASS.md): retaining the same two addresses across iterates rather than estimating their disagreement separately.
- [Gilbreath first-odd Lucas checksum](https://github.com/eliottcassidy2000/math/blob/main/research/gilbreath-first-odd-next-bit-lucas-minimum-checksum.md): one hidden difference bit can be read at a named scale. The present code has a real arithmetic transport proof; this does not imply it for actual prime gaps.
- [Chan–Pak/Collatz valuation clocks](https://github.com/eliottcassidy2000/math/blob/main/research/chanpak_collatz_nested_prime_valuation_clocks_euclid_20261214.md): preserve odd-prime residues while writing a higher dyadic mark. These nine-gap blocks make the operation noncommuting while keeping the common lattice primitive.

The remaining issue for Chan–Pak is to bring the height cost of a distinct digit down drastically and also choose the absolute target (not just distinguish and sieve the output).
