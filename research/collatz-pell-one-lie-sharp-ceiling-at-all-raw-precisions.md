# Higher precision does not lower the one-lie prime ceiling

The [four-read fault result](https://github.com/eliottcassidy2000/math/blob/4b7960ec5b13ed2c38f1be8e7f682a1c62854781/research/collatz-pell-37643-digit-one-lie-distinct-prime-budget.md) has the same sharp ceiling **3,162,011 even if each smaller prime can be read to any finite power**. Each prime still contributes at most one report, and 37643 itself is supplied only at coarse precision. Feedback does not lower the ceiling. The key is to choose a reflection midpoint only in the nuisance coordinate, not in the digit being decoded.

Let d=37643 and p=225859. The [regular-lift calculation](https://github.com/eliottcassidy2000/math/blob/3aae801e8c6b0f5436d6655c4349b2e39d3d4619/research/littlewood-collatz-pell-two-folded-relays-sharp-smaller-cap.md) gives order 2d p^(a−1) at precision p^a. It lifts the even reflection exponent R from R≡67822 mod 2d, with U^R=ρ modulo p^a. This persists because U^(2d) generates the full norm-one reduction kernel at the regular unramified prime p.

## Keep the high-precision read but lose the digit

Take any finite bank strictly below 3,162,011. Ignore the two reports at 752861 and 2032721 for the purpose of constructing an ambiguity. Except at p, all remaining relay periods are free of d, even at higher precision: the [prime scan](https://github.com/eliottcassidy2000/math/blob/e301e65595b611357f79c1b27802dcd5fca1271c/research/collatz-pell-next-37643-relay-three-smaller-clocks-fold.md) excludes the factor in the base period, and lifting a period multiplies it only by powers of its own prime. The target read is coarse and does not acquire d. For the rational label formula at 2 and 3 one can first clear denominators and check the unit at finitely higher precision; their ramified orders still have no such factor.

Let L be the lcm of the kept periods other than p's, together with the original rung and coarse-anchor guards. Extend the prescribed exponent progression by requiring the *same* residue for e,e' modulo L and imposing
```
2 e ≡ R mod p^(a−1).
```
The original coarse guards do not involve p, so this added restriction is consistent. It is intentionally allowed even when another read sees some of the p-coordinate: that read will just receive the address of this selected nuisance phase. In parity the congruence 2e≡R already holds.

Now choose any e mod d distinct from R/2 mod d; take e'≡R−e mod d. Because d∤L, CRT joins both to the common residue modulo L and to the same chosen nuisance residue modulo p^(a−1). Thus e+e'≡R mod 2d p^(a−1), exactly the condition for equal raw reports at p^a. The two actual seeds have different fine digits, agree at all kept primes, and can differ only at 752861 and 2032721. A received vector that takes one of those two reports from each seed is within one substitution of both.

This extends the earlier low-cap argument: it is not necessary to assert that every other clock below the larger ceiling is blind to the nuisance p-coordinate. In fact at 1355153 the U-period contains 225859: U^1355154=1 and U^6≠1 there. The construction agrees at that clock by design.

An adaptive strategy using distinct primes below the cap has bounded depth (there are finitely many primes), and every selected finite modulus has finitely many possible replies. Its entire tree therefore uses a finite set of precisions. Apply the same construction to the greatest queried precision at each prime. The same corrupted vector induces identical transcripts. The four first-power reports at the ceiling still suffice, so higher precision cannot reduce the required largest prime.
