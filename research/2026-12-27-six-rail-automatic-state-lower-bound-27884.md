# Six-rail positive-seed automata need tens of thousands of states

The two [six-rail renewal gates](https://github.com/eliottcassidy2000/math/commit/494715a710a782938567d65ae56db01548eb6258)
at spacing 96 have times 84 and 168, odd counts 53 and 106.
Put M=2^84, a=3^53, beta=a/M>1 and

    gamma=ln M/ln beta=27883.4636541991...

**Theorem (fixed clock).** For any positive ordinary integer perpetually
using the binary 168-step bank, its gate tape cannot be q-automatic
in a leading-zero-normalized q-DFAO with fewer than **27,884 states**,
for ANY base q>=2. The same holds for a q-uniform fixed-point source
on fewer than 27,884 symbols coded to these two gates.

**Variable-length version.** For the actual prefix-free bank of
84- and 168-step gates, the corresponding state lower bound is
**13,942** without any assumption on the source. For primitive
q-uniform sources, it strengthens back to 27,884.

This is far stronger than the bound obtained by comparing the total
number of possible pairs of source states with factor complexity.
It uses one repeated source state in an initial bounded segment,
then inflates it to macroscopic repeated factors.

## Physical repeated-factor inequality

Take any positive perpetual address. Denote by s_j the elapsed clock
time at label j in units of 84 shortcut steps. Thus for the unequal
clock, s_j is a sum of weights 1 or2; for the fixed 168 clock use
s_j=2j. At each boundary the positive physical first rail obeys
x_{j+1}=beta^(s_(j+1)-s_j) x_j + c_i with 0<c_i<=C, where C is a
constant over the finite gate alphabet. Because s increases by at
least one, dividing by beta^s and summing a geometric series gives
x_j<=K beta^s_j with a finite K depending on the start.

Every prefix is strictly growing, so all boundary values are
distinct. If two label factors beginning at i<j agree over a word
of weighted duration ell, then both physical starts belong to the
same residue cylinder modulo M^ell (compose the odd affine inverse
maps). Hence

    M^ell <= x_j-x_i <= K beta^s_j,
    s_j >= gamma ell - O_x(1).                            (1)

This is unconditional for such a hypothetical positive seed, even
when factor occurrences overlap and even if the tape is not
automatic.

## Inflate the first repeated source symbol

Let the infinite state tape be a fixed point of a q-uniform
substitution on s symbols, with a coding sending each symbol to
one gate. In the first s+1 symbols, some two equal symbols occur at
indices i<j<=s (zero-based). Apply the substitution t times.
The corresponding two blocks, each of length q^t, are identical
after coding and begin at indices i q^t and j q^t.

At fixed clock their duration is 2 q^t and the later start has
elapsed duration 2 j q^t. Apply (1), divide by 2 q^t and let t grow:
j>=gamma. Thus the integer s>=j>=ceil(gamma)=27884.
For unequal clocks the repeated block lasts at least q^t units,
while the later start is at most 2 j q^t units. The same calculation
gives 2j>=gamma, i.e. s>=13942.

If the q-uniform source is primitive, its normalized incidence
matrix has a common limiting letter-frequency vector for every
initial symbol (Perron-Frobenius). The mean gate duration mu>0
of any substituted symbol tends to that same value. Thus the
repeated block lasts (mu+o(1))q^t and the later start lasts
(j mu+o(1))q^t, recovering j>=gamma.

A leading-zero-normalized DFAO in arbitrary base q gives exactly
such a q-uniform state substitution: replace state v by the list
of states reached on digits 0,...,q-1, with output coding. The
initial state has zero-loop and the fixed point lists states
after reading successive nonnegative integers. This supplies
the asserted state interpretation. No restriction on q is required.

The numerical ceiling follows from exact integers:
3^(53*27883)<2^(84*(27883+1)), whereas
3^(53*27884)>2^(84*(27884+1)). These confirm
27883<gamma<27884 directly by exponentiating the inequality.
Both comparisons were evaluated with arbitrary precision integers.

## Scope and connections

This strengthens the simple p(k)>=gamma*k-O(1) fixed-clock factor
complexity obstruction. It is the same weighted repeat budget
as [the earlier automatic repeat observer](https://github.com/eliottcassidy2000/math/commit/c3bc7a21),
but now with the near-neutral 84-clock and physical six-rail
cylinders. The unequal-duration proof retains the literal elapsed
time, not merely label count.

This does NOT prove there is no automatic address with enough states,
nor exclude all morphic words merely by counting states; it is a
necessary finite-state complexity bound. Separately, the earlier
binary-source morphism transcendence results apply wherever their
hypotheses hold to the parity tape formed by these nonerasing gate
blocks. A nonperiodic positive integer address is still not known
or excluded in general. The guarded scalar-map formulation is an
exact restatement of that open integrality constraint.
