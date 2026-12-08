# The 64 boundary: a moving pivot preserves a repunit's two-run schedules

## Result

For every a≥2 put M=2^(2a)−1. There are two explicit marked clone families
with counts L_t=1+M·2^t and R_t=3+M·2^t (t≥1), with a literal common
two-run schedule set. Starting at the old core H=M, one added vertex gives
L_1=2M+1. From each L_t either binary child is then physical:

    clone in place:              L_(t+1)=2L_t−1;
    move the pivot and clone:     R_(t+1)=2L_t+1.

This proves a second sign **at every point on the whole old ray**. It is not
a closed recursively ready family for arbitrary signed words. The plus
edge is a rewrite, not an induced extension, so it does not contradict the
[63/127 induced obstructions](../chanpak_63_binary_fork_clone_20261208/README.md).

## 1. Construction and the exact itinerary readout

Take a transitive spine B followed by A, where B=(b_0,…,b_(b−1)) has b=a+1
vertices and A=(a_0,…,a_(a−1)) has a. Add pivot z and an ordered transitive
clone block X of t vertices. Every B beats X; X beats every A. Only the
following pivot comparisons distinguish the two readings:

| Reading | Among B and A, z beats | Between z and X |
|---|---|---|
| L | b_0, b_(b−1), a_0 | X→z |
| R | b_0 | z→X |

Thus the rewrite reverses two old arcs and the contacts of the moving
pivot to X, keeping the rest of the board unchanged. The earlier labelled
63 board is exactly L with a=3, B=(6,7,5,3), A=(1,2,0), and z=4.
Here the two old arcs are {1,4} and {3,4}. The match between the physical
cut and the new reading is from crossing arcs that share one **tail** to
crossing arcs that share one **head**. Either way any gap between visits
to X has to go through z, so three visits are impossible.

For exactly two visits, choose the nonempty proper subset of X going
in the first visit. Its complement goes in the second, both in order.
The exterior placement has two independent marked coordinates:

* In L, between the first visit and z is a subset S of A in order.
  The only forbidden S is {a_0}, since its last vertex would lose to z.
  After the second visit is A\S. In R, S can be any **nonempty** subset
  (it leads to z). Take S↦S symmetric-difference {a_0}. This identifies
  the two lists, with nonzero binary words as the common tags.
* In L, before the first visit is a prefix **placement** P⊆B in order
  (it need not be an initial segment of B). The remaining B must start
  with b_0 or be exactly {b_(b−1)}, because z has those outgoing arcs
  into B. In R, the remaining B must start with b_0 or be empty, in
  which case z goes immediately to the second visit. The regular tags
  P⊆B\{b_0} are identical in both readings. The old exceptional tag
  P=B\{b_(b−1)} becomes the new exceptional tag P=B.

There are no other exterior schedules: B→A rules out A followed directly
by B; z is the unique doorway back into the in-side of X. In particular
the shared two-run schedule count is

    (2^a−1)(2^(b−1)+1) = (2^a−1)(2^a+1) = M.

This identifies the actual two-visit paths, **not just their count**,
and works at every clone length, with the same choice of clone subset.

For the one-visit count contract X to x. All except z form the transitive
spine B,x,A with positions 0,…,a+b. Use the
[exact apex polynomial](../cullen_woodall_carmichael_spokes_20261208/README.md):
the contribution of a beat at position i is 2^(s−i) for i<s; two beats
at gap d subtract 2^(d−1)+[d=1]; add one overall. The beat masks of z
are positions (0,b−1,b+1) in L and (0,b) in R. Since b=a+1 their
one-visit counts are 2^(2a+1)−1 and 2^(2a+1)+1. With X absent,
positions (0,b−1,b) give the old count M. Adding the two-run term
M(2^t−2) proves both formulas. The choice b=a+1 matters: for general
b≥3, a≥2 the one-visit difference is 2+3(2^(b−2)−2^(a−1)),
and the same two-run count (2^a−1)(2^(b−1)+1) appears on both sides.

At the microcosmic a=3 this gives two genuine departures from every
old-rail H; the first few are 127→253/255, 253→505/507,
505→1009/1011. Neither the first 125 nor the 63-preserving induced
version of 255 is asserted to exist. A finite extra observation:
starting with the old labelled A=(16,5,17,7,74,31,175,63), reverse
{2,4} and {5,6}, and use clone outmask 2 into that exterior.
Its one-visit count is 133, and the two-visit schedule count is 63
(from H at two clones =259); every forward crossing shares its U-tail.
Thus it gives the whole intercept-7 ray 7+63·2^t, allowing
255→511 on the positive branch. This still does not supply an intercept-5
ray for the other child. In the fixed-slope bank, intercept b changes
by b↦2b±1, so a finite bank of intercepts cannot implement arbitrary
sign strings starting at 1. A genuine global solution must reallocate
the binary address into a different slope or a different kind of reader.

## 2. From the physical schedules to an actual 8×8 address board

In general put q=2^a. The tournament's common two-run coordinate is
nonzero q-symbol × (q regular tags and one star). Choose a basis for
F_q over F_2, and choose labels for the regular B-tags. Map these
addresses into the q×q board by

    (u,v regular) ↦ (v,v+u),    (u,star) ↦ (u,u).

Since u≠0, this is a bijection onto all cells except (0,0). The regular
directions account for q(q−1) off-diagonal cells; the starred tag gives
the q−1 nonzero diagonal cells. Under F_(q²)≅F_q², each fixed v gives a
projective direction via the line spanned by (v,v+1) (use vectors
(u·v,u·(v+1)) instead of the displayed additive-board layout if the
rows must literally be punctured field lines), and the star gives the
line spanned by (1,1). This is a choice of coordinates; it does not
claim field automorphisms come from relabelling the physical tournament.

At q=8, the earlier 56/7 split by a named crossing is now structural:
4→6 gives the eight regular directions, 4→3 the starred direction.
The same 64 ordered pairs have a second projection: view their entries
as bits and retain the **signed** coordinate difference in {−1,0,1}³.
Every ternary word appears, and its fiber has size 2^(number of zeros):
eight singleton fibers, twelve double fibers, six quadruple fibers
and one eightfold fiber. If the (0,0) cell is removed, only the zero
fiber loses one. This supplies depth-three addresses for the 27
primitive triples at depth three in the Berggren tree (after choosing
which child is −, 0, +). It is an address map, not an assertion that
the tree's branches give symmetries of the tournament.

The [earlier chess/flag 39](../fifteen_flag_39_and_joint_marks_20261204/README.md)
is an incidence budget on the binary prefix tree: 15 prefix tokens
plus 3×8 leaf-ancestor incidences. The ternary tree has 39 edges at
depth three or earlier, in layers 3+9+27. The agreement does not
persist in higher dimensions: binary depth h gives (h+2)2^h−1,
ternary depth h gives (3^(h+1)−3)/2; at h=4 the latter is already
120 versus 95 and grows faster thereafter. What persists at every
h is the signed-difference map {0,1}^h×{0,1}^h→{−1,0,1}^h
with its exact fibers, not the equality of the two budgets.
This is consistent with the older
[Berggren collision work](../prime_cycle_surfaces_20261207/README.md):
a projected address match is not a full match of physical moves.

## 3. The three 3x+1 steps that connect 27, 23, and +100

In the odd-to-odd Collatz version use the recorded denominators (2,4,2).
This exact branch word is legal precisely for n≡27 mod 32. Its endpoint is

    C_(1,2,1)(n)=(27n+23)/16.
    27+32j → 41+48j → 31+36j → 47+54j.

The affine formula follows by composition. Oddness of the final
quotient requires 27n+23≡16 mod32, hence n≡27 mod32; this also makes
both intermediates odd. The three steps erase the starting residue
modulo 27 at a fixed phase, leaving 47≡20 mod27. Such a fixed branch
word does not describe the whole Collatz map, since mod27 alone
cannot decide the denominators.

The constant 23 is the ninth prime; it is also the carry in this
three-step word, not a numerical approximation. Its role is distinct
from its appearance in the old expression 99·2^k+23: their numerators
cannot agree (27 does not divide 99·2^k). At j=1 the very same branch word
has **all four entries prime**, 59→89→67→101. In the requested
post-100 quartet {101,103,107,109}, only 101 is in this endpoint progression;
103 and 107 do occur later on the original 27 trajectory, in the opposite
order 107 then 103. The four affine forms are jointly admissible in
the prime-tuples sense: they are always odd, mod3 only the source form
can vanish (avoid one residue), and for p≥5 at most four residues
are ruled out. Infinitely many simultaneous prime instances are not
proved. Endpoint primes alone follow from Dirichlet.

The first nine primes certify primality by trial division below 29²,
the next missing prime squared. The first 25 primes (last 97) do the same
below 101², so the same bank fully sees both the +100 quartet and
10007,10009,10037,10039 just past 100². This is an exact difference of
sieve horizon, not a periodic law for primes. Extending the old
[first-25 square-sum rail](../gamma99_first25_prime_detours_20261201/README.md),
the four primes' square-sum contacts back into that bank are

    101 → 43 (12²),   103 → 41 (12²),
    107 → 37 (12²) and 89 (14²),   109 → none.

The common 12² condition reflects 101,103,107 to three different
prime packets of the [840-clock atlas](../first25_prime_pi_840_clock_20261204/README.md).
No single reading (sieve, square-sum, Collatz itinerary) treats all four
the same way.

Replay: node replay.cjs. It checks literal products of path tags, exact
Hamiltonian counts for finite instances of both rails and the three
labelled 63 readers, and the stated arithmetic controls. The marked
construction gives the all-order result; the replay is not used as
the induction.
