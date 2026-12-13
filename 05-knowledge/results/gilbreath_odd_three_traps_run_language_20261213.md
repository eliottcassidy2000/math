# The odd Gilbreath 3-trap is a bounded-run language, exactly

This is the sign-free odd analogue of [Euler's even-trap Pascal reconstruction](https://github.com/eliottcassidy2000/abstract-structures/commit/a072b3721a757159f11ec2ba50c45a01fafa5e41).
It is exact at the level of allowed residue words, not a claim of
occurrence for actual primes.

**Theorem.** Let n≥r+2 and r≥2, and let c₁,…,c_n be an ordered word
in {+1,−1} modulo 3. There is a strictly increasing sequence of
positive odd integers with exactly these residues whose half-gap
row has D^r identically zero modulo 3 if and only if either
- the residue word is constant; or
- every monochromatic run has length at most r.

For every admitted word the lift may be chosen to have D^r
identically zero as integers. Consequently on a block of actual
odd primes larger than 3, a run of r+1 identical residues together
with even one opposite mark anywhere in the block *rules out*
an all-3-divisible block at depth r. This excludes {0,m} traps
whenever 3 divides m. At depth 1 only the constant residue words
are admitted (when the prime word has length at least three).

## What signs can be forgotten, and why

Over F₃, after one absolute difference the next residue is zero
if and only if the two parent residues are equal. If they differ,
the two possible nonzero residues are exactly the two possible
signs. There is no extra compatibility obstruction when lifting
from a residue chain to integer heights along a line: given
actual nonnegative children b_i and specified parent residues u_i
with this zero/nonzero compatibility, choose an integer sign s_i
so s_i b_i≡u_(i+1)−u_i modulo 3. Integrate the increments s_i b_i
from a sufficiently large starting height congruent to u_1.
This can make every parent height strictly positive. Starting
from an all-zero terminal row and repeating upward realizes every
compatible chain. It does not force the original integers to be
prime.

## Eliminate the intermediate sign sheets

For an arbitrary ternary row u, an r-step chain to all zeros exists,
for r≥2, exactly when u is constant or all its equal-symbol runs
have length at most r−1. For r=2 the intermediate row must be
constant. It can be all zero precisely when u is constant, and
all nonzero precisely when u has no adjacent repeats.

For the induction, the intermediate row v must have zeros exactly
at adjacent equalities in u. If u is nonconstant, v has at least
one nonzero. If v is constant it must be nonzero, requiring u to
have no adjacent equalities. Otherwise the induction bounds the
runs of v; the immutable zero runs of v are one shorter than the
runs of u. This proves necessity. For sufficiency, after setting
the required zero locations, alternate 1 and −1 within each
nonzero run of v. Its nonzero runs of equal symbols then have
length one; only the forced zero runs constrain the induction.
The constant u case uses v=0 separately.

Now write u_i=(c_(i+1)−c_i)/2 in F₃. A repeated nonzero value
in consecutive half gaps would give a three-term nonconstant
arithmetic progression of residues, which uses 0 and is excluded.
So every nonzero run in u has length one. Its zero runs are exactly
one shorter than constant-residue runs in c, and u constant means
c constant. This proves the characterization. Convert positive
half gaps to strictly increasing odd terms by choosing an odd
first term with residue c_1.

## Zeckendorf guard and the prime barrier

For n≥r+2 the two classes are disjoint. The number of admitted
words is 2+2C_r(n), where C_r(n) counts compositions of n into
parts 1,…,r (the ordered run lengths, with the first sign
chosen separately). At r=2 the compositions are monomer–dimer
tilings; dimer starts give nonadjacent Zeckendorf-type marks.
Their exact count is 2+2F_(n+1), with F₁=F₂=1. The run
constraints can be read from both ends, or in any overlapping
cover provided one keeps the run lengths at the joins.

For fixed r the allowed language therefore occupies an
exponentially small fraction of all sign words, since C_r(n)
grows at rate λ_r<2 characterized by Σ_(j=1)^r λ_r^(−j)=1.
This is a counting theorem for possible residue words. It supplies
no uniform monochromatic-run or mixing bound for consecutive prime
residues, especially when r grows with the depth. It is only a
local exclusion test for the 3-divisible trap branch of
[Chase–Hunter–Tao's deterministic criterion](https://arxiv.org/html/2607.08712v1#S1.SS4).

## Glue the even and odd tests in one integral lift

A word c_1,…,c_n of units modulo 12 specifies both a word of signs
modulo 3 and a bit tape e of residues modulo 4, e_i=(c_i−1)/2 mod 2.
For any depth r≥2, some strictly increasing positive odd lift of this
word has D^r of its half gaps identically zero as integers if and
only if both tests hold:

1. (I+S)^(r+1)e=0 on its full finite valid domain;
2. the mod-3 word is constant or has every run of length at most r.

Necessity is as above and by parity linearization. For sufficiency,
the mod-2 rows are prescribed by linear differences, down to zero.
Choose compatible ternary rows by the run theorem. Starting from
the same all-zero **integer** final row, lift upward. The sign needed
to integrate each child modulo 3 is free modulo 2 because both signs
coincide there. The starting height of each row can be chosen
simultaneously in both residues by CRT modulo 6, and increased by
multiples of 6 to make that row positive. Finally take the first
odd term in its prescribed class modulo 12 and integrate the
positive half gaps. The proof glues the signs in one integral
trajectory, rather than producing two unrelated lifts.

The recurrence in the first test has order r+1 and both endpoint
coefficients one. Thus exactly 2^(r+1) length-n bit words pass:
choose any block of r+1 consecutive bits and extend in both
directions. The two residue projections of units mod 12 are
independent. For n≥r+2 the exact number of mod-12 words allowing an
integral zero lift is therefore

    2^(r+1) · (2+2 C_r(n)).

This joint test is necessary for a {0,m} trap when 6 divides m,
not a sieve prediction for primes and not a bound on the sizes of
the lifted gaps.
