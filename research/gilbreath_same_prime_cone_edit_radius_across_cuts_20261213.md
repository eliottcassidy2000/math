# The same Gilbreath cone has edit radius one at one cut and six at another

[Euler's middle-out release diagnostic](https://github.com/eliottcassidy2000/abstract-structures/commit/6301931d3ed7d250e5aaeab7bee71dfe4f9532fe)
finds a six-edit margin in the 42-site cap box for prime depth
63,645. That margin is real in its own box, but is **not
invariant under moving the cut upward**, even preserving
every parity bit and staying cap three. A comparison word with a single frozen violation at the
cut three rows higher has six frozen violations at the later
cut; the cuts have different free coordinates. This is a concrete reason to retain the integer
relation between overlaps, not independently chosen caps.

## One legal comparison word, four cut faces

Take the old [mixed-height cap replay](https://github.com/eliottcassidy2000/math/commit/f14f91d90c14cfc273e3974506f3c2e2c336458c),
with the larger settings that first leave depth 63,645
unresolved, before the cap-three patch. For target depth
T=63645, a cut d rows above it uses the first d+1 caps
at row T−d. The original cap box at d=44 is, zero-based,

    0,1,0,1,1,0,0,0,0,1,2,2,2,3,2,2,2,3,2,2,2,3,2,2,3,3,2,2,3,3,3,3,3,2,2,2,3,2,2,3,3,2,2,3,2.

The following comparison word differs from this allowed
parity box at exactly one frozen site, number 9:

    0,1,0,1,1,0,0,0,0,3,0,0,0,3,0,0,0,3,0,0,0,3,0,0,3,3,0,0,3,3,3,3,3,0,0,0,3,0,0,3,3,0,0,3,0.

It stays in {0,1,2,3} and has the prescribed parity
everywhere; site 9 was locked at 1 and is now 3.
All other entries lie within their original parity caps.
Evolve this one word by absolute differences. Its sets
of violated frozen caps on the four consecutive cuts are

| distance to apex | violated sites |
|---:|---|
| 44 | 9 |
| 43 | 8,9 |
| 42 | 7,9,11 |
| 41 | 6,7,8,9,10,11 |

It gives apex exactly 2. This does not say that one changed
site causally changes all six later sites. Restoring site 9
with the same free entries gives apex 0, but this baseline
already violates later caps 10 and 11. The single-site causal
cone can reach only sites 6 through 9 in three rounds. The two
marginal box optima differ precisely because the free earlier
choices are not constrained by all later caps.

At d=41, those six are in the
common core of the four windows, so at least six edits
are genuinely needed to make the apex hot at that cut.
At d=44, the cap-three certificate already says zero
edits cannot suffice: site 9 is a locked nonextreme
mark in the common core there. Thus the two exact
radii are one and six, not just upper estimates.

## Whole-cut profile and the exact transfer rule

For these same cuts d=41,…,128, the target's last
nonzero parity row is fixed at absolute depth 63,639.
Thus the [single Lucas band](https://github.com/eliottcassidy2000/math/commit/c8275767cd0f4728c4504ca8832efb25c0b3f489)
always has starts 0,2,4,6 and window length a=d−5.
The core [6,a−1] grows as the cut moves upward, but the
set of frozen nonextreme marks there does not grow
monotonically.

To reproduce the minimum edit count, take z_i=1 for
extreme. If U_i=1, assigning z_i=1 costs one; if U_i=0,
assigning z_i=0 costs one; any other assignment costs
zero. Use Euler's run-cut dynamic program: a transition
from the previous zero i to the next zero j fills the
intervening run with ones, charges those sites plus
the zero at j, and XORs the parity of valid Lucas
starts in [i+1,j−a]. With sentinel zeros at −1 and
d+1, minimize ending with parity one. In all 88 cuts
the exact optimum equals the number of pinned
nonextreme sites in the common core; the program checks
that suitable allowed wing choices attain that lower bound.
The frequencies of costs 1 through 6 are respectively

    14,16,26,24,5,3.

An implementation can instead retain actual integers
between cuts; the table above directly checks one joint
trajectory. These are alternate boxed perturbation
models around the same actual cone, not possible edits
to the actual underlying prime sequence. The prime
certificate itself remains valid.
