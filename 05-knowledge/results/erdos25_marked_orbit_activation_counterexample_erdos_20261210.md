# Erdős #25: arbitrary low-conductor orbit marks can break density

**Status:** PROVED counterexample to an **extended marked-orbit model**,
not to [Erdős #25](https://conjectures.io/problems/erdos25-erdos-25).
It identifies an obstruction to removing the positive-witness
hypothesis in the [prime-insertion comparison](erdos25_prime_insertion_reservoir_erdos_20261210.md).

In the extended model a rule reads a valuation condition with
base modulus m and an additional unit mark; its activation date is
m, regardless of the larger period needed by that mark.
There is a system of such rules with distinct base moduli and with
common active unit conductor at most (log X)^6, whose activated hit
set has no logarithmic density. The unit mark for each rule can be
a single residue at just one prime.

## Construction and proof

Choose blocks [B_j,X_j] with disjoint increasing integer endpoints,
where `X_j=floor(exp((log B_j)^2))`. After choosing B_j, take a
prime q_j between (log X_j)^2 and 2(log X_j)^2, possible by
Bertrand's postulate. For every m in the block include one rule,
activated at n≥m:
`
           m divides n  AND  u_qj(n) ≡ u_qj(m) mod q_j,
`
where u_q(n)=n/q^{v_q(n)} is the q-adic unit. The block hits
every integer in [B_j,X_j] by its diagonal witness m=n.
At X_j, the normalized harmonic hit count is therefore at least
`1−log B_j/log X_j+o(1)→1`.

Under Haar on the profinite integers the q_j-unit is uniform
independently of all valuations. The undelayed Haar mass of a
rule is exactly 1/[m(q_j−1)]. Thus the whole block has Haar
mass O(1/log X_j); arrange B_j so fast that the sum over
blocks is less than 1/10. Write W for the Haar mass of the
full undelayed union and W_j for that through block j.

Any finite prefix through block j has logarithmic density W_j.
Indeed cap the valuations on its finitely many marked primes;
outside a finite union of high prime-power multiples the
conditions become ordinary periodic tests. The discarded
Haar and harmonic masses can both be made arbitrarily small.
Finite activation changes nothing in the limit. Choose a quiet
cutoff Y_j>X_j at which the first j blocks have normalized hit
count at most W_j+2^(−j). Start the next block after Y_j.
No future rules are active at Y_j. Conversely every fixed prefix
lower-bounds the limiting inferior by its Haar mass. Hence
the limiting inferior is exactly W<1/10, and the limiting
superior equals one.

Also require ∏_{i<j}q_i≤log B_j when choosing B_j, which is
compatible with all previous conditions. For every X≥B_j
before the next block starts, the common active unit conductor
is then ≤q_j log B_j≤(log X)^6 for large B_j. The extra phase
information is at most one digit per marked prime. ∎

## Why this does not extend to the original conjecture

The condition m|n with the extra unit mark is not one class
modulo m. For example, if q_j does not divide m and one
restricts to the q_j-unit branch, the combined condition
is a single class modulo m q_j, not m. Its diagonal point
n=m lies below m q_j. Activating at the full singleton
modulus would delete precisely that witness. Thus a proof
using a large-conductor marked model must keep track of the
relation between the phase precision and the activation
modulus. Simply solving arbitrary marked orbits at the
base valuation activation date is impossible.

## Addendum: even a polylogarithmic activation margin can fail

Allow each marked rule to specify a finite *set* of unit residues
rather than one. For any fixed κ>0, the extended model still has
an oscillating system if the valuation activation m is replaced
by `m(log m)^κ`. Its common active mark conductor remains a
fixed power of log X (depending on κ).

Use the same separated base blocks [B_j,X_j]. Within block j,
let P_j be the primes between (log X_j)^κ and (log X_j)^(2κ).
Choose q_j prime of order (log X_j)^(2κ+2) and at each base m
accept the unit marks `{u_{q_j}(p m):p∈P_j}`, still requiring
m|n. Every n in `[B_j (log X_j)^(2κ), X_j]` divisible by
some p∈P_j then hits with base m=n/p: m is in the block and
p≥(log m)^κ, so it passes the new activation margin.
The discarded small initial interval has normalized harmonic
mass o(1). Under the harmonic law, the divisibility flags for
this polylogarithmic prime set are approximated in total
variation by independent Bernoulli(1/p) flags (Kubilius and
partial summation, as in the valuation-orbit proof).
Mertens gives `Σ_{p∈P_j}1/p→log 2` and `Σ_{p∈P_j}1/p²→0`.
Thus the block hit proportion at X_j is at least 1/2−o(1).

The block Haar mass is at most
`H_{X_j}|P_j|/(q_j−1)=O(1/log X_j)`, summable with rapid
separation. Quiet cutoffs as before give liminf W<1/10.
Requiring the product of past q_i to be at most log B_j
keeps the current common conductor ≤(log X)^(4κ+6) for
large stages. Hence even a prescribed fixed power of log m
as activation delay cannot replace a delay tied to the full
phase precision in this multi-mark model. This construction
does **not** give the same strengthening with just one
unit mark per base rule, nor a counterexample to singleton
rules activated at their full moduli.

The same argument permits any fixed subpower delay
`m exp((log m)^α)`, 0<α<1, if the common conductors are
allowed to grow subpower rather than polylogarithmically.
Choose `log X_j=(log B_j)^ρ` for 1<ρ<1/α, use the prime band
`exp((log X_j)^α)≤p≤exp(2(log X_j)^α)`, and take
`q_j≍exp(3(log X_j)^α)`. Its harmonic prime mass still tends
to log 2, the Kubilius error is o(1), and log B_j/log X_j→0.
The block Haar cost tends to zero faster than any inverse
power of log X_j. The product of earlier q's can be made
negligible at the next B_j, so one obtains common conductor
≤exp((log X)^η) for any fixed η with ρα<η<1.
As above, the marks use sets of unit residues, not singletons.
