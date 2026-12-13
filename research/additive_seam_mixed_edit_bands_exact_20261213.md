# Exact mixed-edit bands with no search over geometric embeddings

Fix a slope L in units q/8. For sufficiently large rank, the exact offsets from M₀+Lq/8 are a finite union of explicit intervals of even integers. This extends the [pure cheap-edit bands](https://github.com/eliottcassidy2000/math/blob/9a999fb13e9920e01d4efab1622098061912d868/research/additive_seam_complete_cheap_edit_bands_20261213.md) using the [fixed window theorem](https://github.com/eliottcassidy2000/math/blob/93590183c9cd414040cc2cf0dc54634d43cc47b0/research/additive_seam_fixed_linear_window_finite_edit_theorem_20261213.md).

For each nonnegative solution 3a+4b=L, take a cheap rows and b annihilator rows. The maximal positive interaction in units of two is binom(a,2): positive requires same fiber, and annihilators cannot toggle same-fiber pairs. Put all the cheap rows in one fiber and use affinely independent kernel addresses to turn on any desired number of their interactions; annihilators create no unwanted interactions if all edits share that fiber.

The maximal savings for (a,b) is given by an integer count optimization on 8 phase buckets and 56 typed annihilator buckets. Let c_x count cheap edits at phase x∈F₂³, and e_(x,ℓ) count annihilator edits at phase x of type nonzero covector ℓ∈(F₂³)*. The counts have sums a,b. Using one fixed order on phases, maximize
```
S = sum_(x<y) [c_x c_y + c_x B_y(x+y) + B_x(x+y)c_y + B_x(x+y)B_y(x+y)],
B_x(t) = sum_(ℓ(t)=1) e_(x,ℓ).
```
Indeed across phases x,y a cheap endpoint is always available to toggle; a typed annihilator endpoint is available exactly when ℓ(x+y)=1. Both endpoints must be available. The formula is precise, not a relaxation: take all kernel addresses affinely independent and extend each cheap form using one spare kernel coordinate. Then the cheap form can prescribe its readings against every other edited row independently, and every feasible interaction incident to a cheap endpoint is selectable independently. Only the interactions between two annihilators are forced for a given placement.

For each placement let A=Σ_(x<y) B_x(x+y)B_y(x+y), the forced cross-fiber savings between two annihilators, and P=Σ_x binom(c_x,2), the number of selectable same-fiber positive interactions. There are no other positive interactions. The exact interaction offsets for that placement are therefore all integers in [-S, P−A], in units of two: every cheap-incidence cross interaction and every same-fiber cheap pair can be independently selected. Take the union over bucket counts and over the solutions 3a+4b=L. Conversely each board's placement has this very interval as a necessary bound, since it uses some subset of those selectable pairs. Thus mixed bands have an exact finite integer optimization with no search over geometric embeddings or pair choices.


## Four, not eight, for annihilator-only savings

In a clique of mutually toggling annihilator types, write the phases x_i and types l_i. The phases are affinely independent: if a nonempty even subset summed to zero, pick a phase x_i from that subset. The sum of the differences x_j+x_i over the other phases of the subset is zero, but l_i takes value one on each of the odd number of differences. This is impossible. Hence there are at most four types in a clique. Four are possible on any affine basis, by assigning at each vertex the unique linear form taking value one on the three incident differences. This gives 56 tetrahedra, one for each affine basis as an unordered four-set: of the binom(8,4)=70 four-sets exactly 14 are affine planes.

For fixed multiplicities of the cheap types, the annihilator support at the maximum can be chosen to be a clique. Whenever two occupied annihilator types are nonadjacent, move all of their combined mass to the one with the larger total weighted degree, including its neighbors among the cheap types. This does not decrease S, since there is no edge between those types or inside one type. It decreases the number of occupied annihilator types. In particular for a=0 the minimum offset for b annihilators alone is exactly −2T₄(b), the balanced four-part pair bound, attained by repeating the types of an affine-basis tetrahedron equally. This is a fixed-composition assertion: other solutions of 3a+4b=L may enlarge that cost band. For comparison the all-cheap minimum is −2T₈(a). The difference is affine dependence of the phase positions, not the availability of kernel addresses.


## Every unrestricted slope band is gapless

Let b₀ be the smallest nonnegative b solving 3a+4b=L with a nonnegative integer. Then b₀∈{0,1,2}. In fact this one composition contains the spectra of all other compositions, at fixed L and sufficiently large rank. Replace any three annihilator edits by four cheap edits. Turn the first three into cheap edits at their old phases and duplicate an arbitrary phase for the fourth. Preserve every pair interaction formerly present: the new cheap forms can independently reproduce those evaluation values, taking a spare kernel coordinate to be nonzero. Turn off all interactions incident to the additional cheap edit. Interactions between the unchanged annihilators keep their forced values. This replacement preserves the slope and the full offset. Repeat to reach b=b₀.

With at most two annihilators, A is zero or one. For each placement its interval [-S,P−A] contains 0 or −1, and the set of all intervals contains 0 (all edits in one phase). Hence their union is one integer interval with no gaps. Its top is binom(a,2); the lower endpoint is minus the maximal S among the placements with b=b₀. Multiplying the endpoints and increments by two gives the physical error counts.

There is a short exact algorithm for S. Enumerate the at most two annihilators' typed phases, retaining their fixed interaction A. For each phase x let w_x be the number of those annihilators available to toggle a pair with a cheap edit in x. Then S=A+binom(a,2)+max Σ_x [w_x c_x−binom(c_x,2)] over Σc_x=a. Allocate the cheap edits one at a time to a phase with largest current w_x−c_x. These are eight nonincreasing marginal sequences; taking the largest available increment at each step takes exactly the largest a increments of their union. In particular the exact mixed spectrum does not require a large integer program, a geometric embedding search, or enumeration of different mixtures at the same slope.


### Closed form for the last placement search

Write a for the cheap count after reducing the annihilator count b to 0, 1, or 2. Let G(w,a) sum the a largest members (including multiplicities) of the eight descending sequences w_x,w_x−1,w_x−2,… . Then the savings endpoint is binom(a,2) plus the following bonus:

- b=0: G((0^8),a).
- b=1: G((1^4,0^4),a).
- b=2: the maximum of G((2^4,0^4),a), 1+G((2^2,1^4,0^2),a), and 1+G((1^8),a).

Indeed an annihilator makes exactly one affine half of the phases available for a cheap partner. Two such halves coincide, cross, or are complementary. Coincidence forbids mutual toggling. Complementarity forces it. Crossing can realize it by choosing the marked sites so each lies in the other's available half; both sites must avoid their own halves, and the two exclusive regions are nonempty. Therefore the listed possibilities exhaust the optima.

At b=2 the complementary and crossing options tie for a=0; crossing is best for a=1,2, and ties coincident halves for a=3. Coincidence wins strictly for a≥4. For a≤8 this follows by listing the top eight marginals: (2^4,1^4), (2^2,1^6), and (1^8), with the latter two getting the extra one from the annihilator pair. In all three cases the remaining sorted marginals are eight copies each of 0,−1,−2,…, so no later switch occurs. This gives a closed endpoint formula with a real geometry change: when the cheap side is large enough, the two annihilators should give up their mutual saving in order to share the same four available phases.
