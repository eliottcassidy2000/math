# Fifteen marked probes: from cusp placement to Rule 30 and tournaments

This follows the [two polynomial cusp tests](../fueter_polya_cusp_obstructions_20261209/README.md)
and [Mazur overlap ledger](../mazur_overlap_modular_surface_ledger_20261209/README.md).
The two proposed axes are **admission** (which named boundary states are
possible at all?) and **closure** (which carry back to the right marked
state in a specified context?). They are literal below for spatial Rule
30 and for the indicated marked tournament readers. They are not
a claim that two numbers classify arbitrary tournaments or complexity
problems.

## 1. Four physical ports, three coarse ports

Use [THM-3456](../../../01-canon/theorems/THM-3456-left-permutive-trace-bijection-and-rule30-seed-boundary.md)
for the old free-boundary warning and
[THM-4204](../../../01-canon/theorems/THM-4204-rule30-debruijn-reset-and-dyadic-prefix-saturation.md)
for the already known 41-element monoid. A finite output on an open strip
has exactly one input for each of the four specified right boundary
pairs: solve the local rule \(a\oplus(b\lor c)=d\) for a. Its backward
maps \(\Phi_d(b,c)=(a,b)\) on \(00,01,10,11\) are
\([0,2,3,3]\) and \([2,0,1,1]\). Words in this note are in processing
order, so the maps compose with the last displayed bit on the left.
A periodic strip requires the outgoing pair to agree with the incoming
pair, and the closed multiplicity is the number of fixed ports.

Here is a structural derivation of 41. Identify \(10,11\) to obtain
\(A,B,C\). The induced zero map is \([A,C,C]\), a rank-two idempotent;
the one map is \([C,A,B]\), a 3-cycle c. Conjugating by c and translating
values gives nine rank-two maps (three kernel pairs and three missing
outputs). Composing zero, \(c^2\), zero gives the flipped map \([C,A,A]\),
giving the other nine by rotation. Zero, c, zero gives a constant,
so rotations supply all three constants. The only permutations are powers
of c: rank cannot grow under composition. Thus the quotient has
\(3+18+3=24\) maps, all realized by nonempty words.

For the physical lifts, the final bit chooses an injective map from the
three coarse states into four states, via 0 with image \(\{0,2,3\}\)
or via 1 with image \(\{0,1,2\}\). Each choice gives 24 possible maps
(by putting any coarse map before it). Their intersection is all
eight maps into \(\{0,2\}\), since those are rank at most two before
either final lift. So there are \(24+24-8=40\) nonempty maps and the
separate empty identity. For example the words 0 and 0111 have the same
coarse map but physical image sizes 3 and 2.

## 2. What a periodic reader can and cannot see

For each nonempty physical transfer \(f=\widetilde f\circ\pi\),
where \(\pi\) merges 10,11, there is exactly one physical fixed point
per fixed point of \(\pi\widetilde f\): it is the value of
\(\widetilde f\) on that fixed coarse state. Therefore any periodic trace
after further nonempty transport factors through the coarse monoid.
In particular **no sequence of periodic counts distinguishes 0 from
0111**, even though they have different physical image sizes.

There is one more loss in the periodic readout. All three constant
quotient maps remain constant in composition and have trace one.
Every other map is distinguishable by periodic contexts. Indeed a
context g that is constant a except at j, which it sends to b, has
\[
 \operatorname{tr}(f g)-1=[f(b)=j]-[f(a)=j].
\]
These rank-at-most-two contexts are available. Thus the contexts read
all differences of the one-hot output columns. If two f give the same
differences, the column-wise difference of their matrices is constant;
a nonzero difference of two basis vectors pins both endpoints, so f and
g must both be constant. This proves **22 observational classes** for
nonempty spatial words, rather than 41, 40 or 24. The empty physical
identity has trace 4 if the empty loop itself is separately permitted.
A fixed panel of four (nonempty) suffix probes **111, 0, 1, 01**
distinguishes the 22. The replay checks every \(\binom{21}{3}=1330\)
triple of nonconstant quotient probes and proves no fixed panel of
three suffices; constant probes never contribute information. This
does not assert an adaptive decision-tree lower bound.

## 3. All fifteen nonzero masks and their exact costs

A marked query \(M\subseteq\{00,01,10,11\}\) asks if the current port
belongs to M. The full named response of f is \(f^{-1}(M)\);
composition is pullback, with the empty set adjoined as the zero readout.
The four physical ports therefore give fifteen nonempty masks,
not fifteen monoid elements. Their capabilities are:

| Masks | Number | Finest distinction using this probe and contexts | Minimum fixed binary tests to identify an unknown port in that quotient |
|---|---:|---|---:|
| Distinguish 10 and 11 now, with size 2 | 4 | all four physical ports | 2 |
| Distinguish 10 and 11 now, with size 1 or 3 | 4 | all four physical ports | 3 |
| Nonconstant and do not distinguish 10 and 11 | 6 | exactly the three coarse ports | 2 |
| Whole port set | 1 | no distinction | 0 |

No nonempty future separates 10 from 11; the empty query must be
included to recover them. Whenever a mask is nonconstant, at least
one of the allowed final images \(\{0,2,3\}\), \(\{0,1,2\}\)
has a nonconstant restriction; using all rank-two coarse maps before
that final bit realizes **every nonconstant binary predicate of the
coarse state**. For balanced eligible masks put a second coarse
query on \(\{C\}\) versus \(\{A,B\}\); together these split all four.
For unbalanced eligible masks, one immediate answer leaves three states,
so two total bits cannot work; two more coarse queries suffice.
For the six nonconstant coarse masks two coarse bits are necessary
and sufficient. These are fixed panels of binary questions.

The eight eligible masks form an affine hyperplane, given by the
xor of the 10 and 11 membership bits being 1. The other seven
nonzero masks form its complementary linear hyperplane minus zero.
The following is one **explicit dictionary of all fifteen**, preserving
the archived signed-board distinction 5+3+7, not canonical within a bin.
The bitmask conventions are bit 0=00, 1=01, 2=10, 3=11.

| Mask numbers | Mazur labels in that order | Preserved arithmetic tag |
|---|---|---|
| 4,5,6,7,8 | \(1,C_3,C_5,C_7,C_9\) | ordinary orientation action possible |
| 9,10,11 | \(C_2,C_6,C_{10}\) | requires converse |
| 1,2,3,12,13,14,15 | \(C_4,C_8,C_{12},D_2,D_4,D_6,D_8\) | impossible even with converse |

No Rule 30 symmetry distinguishes the two eligible arithmetic bins
by itself; the split 5 versus 3 is an additional arithmetic tag.
One cannot also preserve the four old pentads in this labeling.
Under the even-subset duad geometry of K6 every affine half-space
of eight labels is the cut \(K_{2,4}\) (pairing with a duad).
The two arithmetic stars and odd pentagon from the preceding overlap
work would put an odd cycle wholly inside that bipartite cut.
This is a proof of an actual compatibility boundary in the dictionary.

## 4. A literal marked tournament reader

Take input ports I of size four and distinct output ports S of
size four, then fifteen probes \(a_M\). Orient \(i\to s\) iff
\(s=f(i)\), and \(s\to a_M\) iff \(s\in M\). Fill within-lane
arcs and all other arcs arbitrarily. The number of two-step
directed paths from i to \(a_M\) with **middle vertex in S** is
exactly \([f(i)\in M]\), hence the entire marked pullback table is a
tournament observable on 23 vertices (or 9 for a single mask).
If the lane mark is removed, this is no longer the asserted readout.
A chain of copies with each intermediate lane required implements
composition, not ordinary unmarked Hamiltonian-path counting.

For the true Hamiltonian observable, the old
[one-hole continuation tape](../chanpak_computational_tapes_20261115/ca_bridge_state.md)
gives a complementary control: all transitive blocks have H=1,
yet its two-visit reader returns \(2^n+1\) on the n-vertex block.
Thus finite absolute port memory here must not be exported to the
unbounded tournament problem. Likewise the [Rule 30 center problem](https://github.com/google-deepmind/formal-conjectures/blob/main/FormalConjectures/Other/Rule30.lean)
evolves a fixed seed through time, not a free spatial boundary word,
so neither the trace panels nor the mask count prove center
nonperiodicity. The polynomial cusp analogy is equally limited:
a local chart can admit an address without the same marked integral
branch closing at the prescribed target.
