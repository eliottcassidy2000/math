# Erdős #25: reserve individual unit frequencies, not their joint conductor

**Status:** PROVED uniform harmonic comparison for valuation rules with a
sparse set of active unit characters. Unrestricted
[Erdős #25](https://conjectures.io/problems/erdos25-erdos-25) stays OPEN.
Builds on the [marked valuation-orbit theorem](erdos25_marked_valuation_orbits_erdos_20261210.md)
and [fair-prime reservoir](erdos25_uniform_harmonic_reservoir_erdos_20261210.md).

## Statement

For a cutoff X consider rules m_i≤X, with a valuation test
gcd(n,m_i)=g_i and a fixed predicate of the normalized p-adic units
`u(n)=(n/p^{v_p(n)})_p`. Assume each predicate is clopen in the
profinite unit group, so finitely many unit digits suffice per rule.
Set z=(log X)^2 and L=log log X. Relax all exact valuation tests at
p>z to their lower threshold, and ignore the rule activations at this
cutoff. For every valuation vector v, write F_v(u) for the resulting
Boolean hit function of formal units u.

Suppose there is one set Γ_X of s_X characters containing the unit
Fourier support of every F_v, with each character conductor at most
(log X)^B for some fixed B. There is no bound on their lcm. Then,
if log(s_X+L)=o(sqrt L), the harmonic mass of the original activated
union is at most its undelayed Haar mass plus o(1), uniformly under
these bounds. In particular any infinite system admitting these bounds
at every large cutoff has logarithmic density equal to its undelayed
Haar mass. The reservoir forcing error is O(log(s_X+L)/sqrt L).

## Proof

Use the independent geometric law for primes p≤X, capped by N≤X,
from the [valuation-orbit theorem](erdos25_general_valuation_orbit_harmonic_erdos_20261210.md).
The cap has probability bounded away from zero. Take reservoir
primes in [exp(sqrt(log X)),X], all above z and all above every
character conductor for sufficiently large X. For any χ∈Γ_X,
multiplying N by a reservoir prime q changes χ(u(N)) by χ(q):
the only local unit coordinate where the normalizing formula differs
from ordinary multiplication is q itself, which χ cannot read.

By Siegel–Walfisz, uniformly over individual conductors ≤(log X)^B,
each nontrivial χ has a positive fraction of separated flags,
namely flags with |1−χ(q)|≥1. Indeed the moduli are at most
(`log(exp(sqrt(log X)))`)^{2B} throughout the range, and a fixed
positive fraction of reduced residues are separated for every
nontrivial character. The harmonic prime mass of the range is
Θ(L), so the flag concentration and uniform-subset argument of
the reservoir lemma apply to the s_X characters only. Except on
an o(1) exceptional set, a random subset R of
k=ceil(C log(s_X+L)) fair flags contains Ω(k) separated flags for
each nontrivial χ in Γ_X. The conditional character mean of
the reservoir product is then O(exp(−c k)) for those characters.

Fix the outside bits; force R to one in the relaxed hit indicator
and to zero in the product cap. This is a pointwise upper envelope
for the original physical event and, as a function of its formal
unit argument, has Fourier support in Γ_X: the forcing merely picks
a different valuation vector and multiplies by a scalar cap.
By Parseval its Fourier coefficient sum is at most sqrt(s_X), so
conditional phase averaging costs only
O(sqrt(s_X) exp(−c k))=o(1). No comparison on the entire unit group
or joint conductor was needed. Return the forced valuation factors
to their original values at cost O(k/sqrt L) after averaging over R,
by the same exchangeable-binomial comparison for the increasing
hit and decreasing cap. Bad flags and subsets cost o(1) because
we are bounding a whole Boolean event.

After this step the unit argument is independent Haar. At each fixed
unit vector, restore low-vector Haar weights by Kubilius and the
high exact valuation tests by the first-witness inequality. This
costs O(log z/log X+log X/(z log z)). Taking the uniform unit
average gives the original undelayed Haar mass. The lower limit
for an infinite system follows from any finite prefix; valuation
tails at its finitely many unit-mark primes can first be cut and
then the prefix is periodic. ∎

## A setting beyond one small phase quotient

The characters used on different valuation charts need not generate
a small group. For example, if exactly one primitive quadratic
character χ_j is read on each possible chart, the only frequencies
are 1 and those χ_j, not products across charts. Their conductor lcm
can exceed every fixed power of log X. One explicit scale choice
uses disjoint tests v_2(n)=e_j, e_j=2^{j³}, with one new quadratic
prime conductor q_j of size comparable to e_j on the jth chart.
At X activating its Jth chart, each q_j is O(log X) and the
pool has O(J) characters, but log lcm(q_1,...,q_J) is Θ(J⁴)
while log log X is Θ(J³). This example separates the hypotheses;
the density of these particular sparse charts also follows more
elementarily.

The assumption must hold for the **relaxed union**, not merely
for each input rule. Interacting unit predicates can generate
products of characters and large individual conductors, even
when each rule reads just one bit. This is the bottleneck in
using the lemma for more general #25 residue data.

**Connection.** The project's primitive-conductor decomposition
distinguishes the size of a joint CRT representation from the
conductors of the modes actually read. The reservoir here uses
that distinction instead of mixing a full phase quotient.
