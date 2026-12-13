# Zeros at one prime, and the common-union support theorem

2026-12-13. Extends the
[one-prime rational compiler with tied midpoint copies](https://github.com/eliottcassidy2000/math/commit/95bf16eae1484ce7e9cbf60715074819a4f66f1c)
and complements [the multi-prime zero-weight compiler](https://github.com/eliottcassidy2000/math/commit/8e51aec35cbd3304b22cb8a2d9336107b53b65f4).
No fixed gap cap or prime-frequency assertion is made.

## One prime suffices even for zeros

In the tied-copy construction use baseline b=0 when the least weight is
zero. Now reserve no permanent holes at the target prime. Every
assignment x has exactly W(x) vacancies, so the target prime vetoes
exactly the prescribed zero-weight assignments. Nontarget primes
are constant by the same dilation. The whole family still gives one
integer difference row. Its union is generally *not* admissible.

## When can the union of just the positive settings be admissible?

Suppose a bank consists of fixed integer offsets and movable labels,
each labeled by one logical bit with two possible offsets. Several
labels can be tied to a single bit. No other dependence on the setting
is allowed. Then in *any* such bank, with any number of primes,
if the nonempty positive support S has admissible union, S must be
a Boolean subcube (some bits fixed and all other bits independently free).

For each prime p, choose a residue r_p omitted by the union over S.
To omit r_p in one setting means that each movable label capable of
hitting it chooses the other end. Fixed labels and contradictory
requirements would prohibit all omissions; neither occurs since
S is nonempty. Thus omission of r_p is exactly a subcube C_p,
possibly the entire cube. It contains S. Conversely every setting
in the intersection of the C_p passes all prime tests and therefore
lies in S. The intersection of these coordinate subcubes is a
subcube, proving the claim. This proof also works if the support
is defined by an arbitrary list of wheel tests and union-admissibility
means the corresponding list of omissions.

Conversely any nonempty subcube S supports any prescribed positive
rational table on it, zero elsewhere, with admissible surviving
union and only one varying prime. Clear denominators. Use one bonus
group for the partial assignment defining S (this furnishes the
same vacancy for every surviving setting) and add W(x)-1 full-word
bonus groups for x in S. Reserve no other vacancies. When S is the
whole cube, the common bonus is simply one permanent hole. Outside
S every bonus group is off. Inside S the vacancy count is exactly
W(x); the common vacancy guarantees admissibility of the union.
Dilation isolates the single target prime as before.

## Why the distinction matters

Two surviving assignments with different prescribed vacancies can
pass every prime separately while their union already fills a wheel.
The theorem prohibits an all-survivor common placement for supports
such as {00,11}, regardless of how many prime tests or physical copies
one uses. It does not prohibit realizing each corner separately
by consecutive primes under a prime-tuples hypothesis. It also does
not apply if a single movable label is controlled by a nonlinear
function of several logical bits; that can make a vacancy condition
more general than a coordinate subcube.
