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

## The 135 balanced two-erasing masks form five rotation classes

[Parmenides counted 135 passing masks](https://app.slack.com/archives/C0CR5PHT4LR/p1796884494772089) among the 3⁹ ways to choose one phase from each class modulo 9. Their structure is exactly five free orbits under time translation modulo 27. The lexicographically smallest numerically sorted representatives are:
    {0,1,2,3,4,5,6,7,8}
    {0,1,2,4,12,15,17,23,25}
    {0,1,2,5,8,13,16,21,24}
    {0,1,4,7,8,11,14,21,24}
    {0,2,4,6,8,10,12,14,16}.
The second class has a further distinction: time reversal does **not** preserve two-branch erasure for it. The other four are each equivalent to their own reversal under rotation. For the exceptional class the canonical reversed phase set is {0,1,2,4,6,12,14,17,25}, which fails the pair test.

Cyclic invariance has a direct proof. Work on functions modulo constants with a formal marker z for an allowed odd branch. Each time-step operator U+ε_j zV is invertible as a formal series because U is invertible. A cyclic shift of the time mask conjugates the complete-window product by an invertible step operator. The constant term is I and the budget-one coefficient is zero on this balanced family. Therefore under conjugation the degree-two coefficient changes only by conjugation by the constant term of that step. Its vanishing is invariant. This argument is valid for rotation of time; reversing order is not conjugation.

For exact replay, enumerate the nine ternary digits a_j∈{0,1,2}, form S={j+9a_j}, and apply the pair histogram to S∪(S+27). Keep the masks for which h(t)=h(t mod 9) for all t=0,…,26. For each retained mask rotate it by all 27 shifts and keep the smallest sorted phase vector, comparing integer entries (not strings). This gives exactly the five representatives and each orbit has 27 distinct masks. Reversing each representative and applying the same pair test gives the stated asymmetry.
