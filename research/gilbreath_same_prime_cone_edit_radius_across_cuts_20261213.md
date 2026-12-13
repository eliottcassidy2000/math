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

## A joint-cut solver detects the first genuine incompatibility

A single top comparison word can attain all four marginal minima
at cuts 44,43,42,41 (the trajectory above has costs 1,2,3,6).
But adding cut 45 makes independent optima impossible. The five
marginal minima sum to 4+1+2+3+6=16; **the true minimum joint cost
on one trajectory is 18**. An optimal trajectory pays 6 at cut
45 and 1,2,3,6 on the subsequent four cuts.

The exact joint algorithm is a shortest path. At a top cut d_0,
let h=d_0−41. Read the top extremality bits in physical order.
Keep (i) the last h bits, (ii) the last zero position, (iii) the
parity of completed Lucas windows. On reading z_i, for each
0≤r≤min(h,i) evaluate the height-r difference of its r+1-site
top window. All the needed bits lie in the short retained
suffix and the parity is fixed. Charge 1 if this integer value
exceeds the old cap at row d_0−r, position i−r. Separately, if
i closes a Lucas window of length a, toggle the output parity
iff its left end is after the last zero. Minimize total charge
over paths ending with output 1. This uses O(n² 2^h) states
over all positions, with at most two transitions per state and
fixed-cost tables computed from the short windows. With small
h the same transition graph can keep separate budgets rather
than a sum. This performs the overlap on the same integer
trajectory, not on independent per-cut minimizers.

For independent replay, the caps at cut 45 are

    0,0,1,1,0,1,1,1,1,1,2,2,2,2,3,3,3,3,2,2,2,2,3,3,3,2,3,3,3,2,3,2,3,2,2,2,2,3,3,3,2,3,3,3,2,2.

Generate the four lower cap rows from the earlier recorded
mixed-height replay, not by evolving these upper bounds as
if they were an exact row. With d_0=45, a=40, the optimal top
z-word is for example

    1100011111111111111111111111111111111111111111.

Its cap violation counts are (6,1,2,3,6). The full sequence
of minimum joint sums for d_0=41,…,47 is
6,9,11,12,18,21,25. This constraint quantifies the need for
a joint trajectory on the actual cone. It does not treat
arbitrary edited cap words as prime-derived inputs.

### Exact early-versus-late tradeoff at the fifth cut

Keep the charge of the first cut as one additional integer
coordinate in the shortest-path state, and minimize the
sum of the other four charges. For d_0=45, the possible
first-cut charges of a hot comparison word and their
exact optimal later costs are:

| first cut | 4 | 5 | 6 | 7 | 8 | 9 | 10 |
|---|---:|---:|---:|---:|---:|---:|---:|
| later four | 16 | 16 | 12 | 13 | 12 | 13 | 12 |

No other first-cut charge occurs. Thus the Pareto frontier
is exactly (4,16) and (6,12): paying two extra marks before
the change of cut saves four after it. The two alternatives
tie under a weighted charge when an early edit costs twice
a late edit. A fixed-edit comparison that retains only the
separate minima would instead admit the impossible (4,12).
