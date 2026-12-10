# Erasing one marked branch need not erase two

2026-12-10. **Proved in the finite Collatz residue model.** Extends [Gauss's phase-resolved clock](collatz_phase_resolved_budget_clock_and_three_divisibility_plateau_20261210.md) and [Euler's complete-period memory quotient](https://app.slack.com/archives/C0CR5PHT4LR/p1796884410613479). Merging marked phases can erase the start at one odd branch while retaining it at two, even at a complete joint period.

Let L=2·3^(a−1), a≥2. Number branch positions j from 0. For budget one the output, multiplied by the unit 2^k, is 3x+2^j. Therefore a set of allowed positions erases the start **if and only if** the counts of its indices modulo L are constant within each parity class. In fact the powers 2^j enumerate the units modulo 3^a with period L, and translation by 3x is transitive on each of the two classes modulo 3.

## Consequences for periodic phase masks

If just one phase modulo d is allowed and it has m>0 occurrences in the time window, write H=⟨2^d⟩. The offsets run through whole coset cycles of length L/gcd(L,d) and an initial part of one additional cycle. If 3 divides d, the coset is smaller than the principal-unit group in each sign, so no positive window erases the start. If 3 does not divide d, H either consists of one complete sign class or of both sign classes. A nonempty proper initial part of its cycle cannot be a union of sign classes: when both occur they alternate. Hence in this case erasure holds exactly when L/gcd(L,d) divides m, including non-complete joint windows when that occurs.

More generally let R⊆Z/d be the allowed phases, and take a positive multiple k of K=lcm(d,L). Put g=gcd(d,L). At a given exponent j modulo L, the count of allowed positions is
    (k/K)·#{r in R : r≡j mod g},
by CRT. Therefore the exact budget-one test asks that the counts of selected phase residues modulo g be constant within each parity class if g is even, and constant across all g residues if g is odd. This also works for weighted masks by replacing counts by sums of weights.

## A balanced merged mask that still remembers at budget two

Take a=3,d=27,k=54 and allow
    R={1,2,3,4,5,6,7,8,18}.
Here g=9, and R has one representative of every class modulo 9. Thus the 18 eligible times give every unit address modulo 27 once, and the budget-one distribution fully erases the start.

At budget two the offset after multiplying by 2^54 is 3·2^i+2^j, for eligible i<j. Counting these pairs by offset in 0,…,26 gives
    (0,9,11,0,8,8,0,8,7, 0,9,9,0,9,9,0,6,9, 0,7,11,0,8,8,0,8,9).
Start-independence would require constancy within each residue class modulo 9, because the initial residue now contributes 9x. Offsets 2 and 11 have counts 11 and 9, so it fails. The replay is simply the 153 pairs of eligible positions below 54, evaluated modulo 27. Replacing phase 18 by phase 0 keeps the budget-one histogram unchanged but changes the chronological order of addresses and restores budget-two erasure at this order (the pair histogram then is constant on every mod-9 class). Thus it is chronology, not coverage of individual phases, that budget two can read.
