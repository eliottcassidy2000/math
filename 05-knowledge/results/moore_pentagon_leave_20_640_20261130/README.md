# Twenty remote sites, 640 contact words, and the pentagon leave

There is a shared chart here, but three different observables. In degree 7, the **21** pairs of root branches and the **20** vertices remote from a pentagon are actual Moore-graph counts. The **640** are the 20 remote sites decorated by the five independent tip directions of their radius-two routes to the pentagon. The directed count **641** has a separate, exact eight-vertex tournament witness; it is not the Hamiltonian count of the 50-site graph.

## 1. Two ways of seeing 7 and 21

The root chart for a degree-d diameter-two Moore graph has d branches, each with d−1 second-layer sites. Between every pair of branches those sites are matched: a second-layer site in one branch must reach the root neighbor of the other branch by a unique two-step path. Each cross edge makes one pentagon through the root. In degree 7 the 126 rooted pentagons split into 21 packets of six, one packet for each pair of the seven branches. Petersen has three packets of two, and degree 57 would have 1,596 packets of 56.

The aliquot chart has a different mechanism. For a≥0, s(5·2^a)=7·2^a−6, so
$$
s(5\cdot 2^a)-1=7(2^a-1).
$$
The coefficient 7 is 2σ(5)−5, not a free parameter. The first two positive shifted values are the Chan–Pak gaps 7 and 21, at a=1 and 2. At a=2, s(20)=22, so dropping the unit proper divisor gives exactly 21. Moving five doublings from 20 to 640 changes the shifted value to 889=7·127 rather than creating a third gap. A separate one-unit readout, 640+1=641, is Euler's divisor of the Fermat number F₅: 5·2^7≡−1 and 5^4≡−2^4 mod 641 imply 2^32≡−1. See [Euler's paper in translation](https://arxiv.org/abs/math/0501118).

## 2. Pentagon leave and Petersen completion

Let C=(c_0,...,c_4) be a pentagon. For d≥3 set q=d−2. Its five disjoint port groups S_i=N(c_i)\C each have size q. The remote set R, at distance two from all five c_i, has q(q−1) sites. Every remote site has exactly one neighbor in each S_i: its unique common neighbor with c_i is there. This produces a word of length five for each remote site, using each S_i as one alphabet. Of its d neighbors, five are these contacts and the remaining d−5 are remote (when R is nonempty). Thus Hoffman–Singleton has 20 remote sites each with five genuine edges to mark. On the tournament completion of these contacts, the five orientations at one site are free; across all 20 sites the 100 tips are distinct edges. There are 640 site/word flags, not 640 global boards (there are 2^100 assignments of the tip directions). The verifier finds four remote pentagons for each of the 1,260 choices of C, consistent with [Hafner's construction](https://www.combinatorics.org/ojs/index.php/eljc/article/view/v11i1r77).

The port graph L consists of perfect matchings from S_i to S_{i+2} around the pentagram. Indeed, a port in S_i and the nonadjacent c_{i+2} must have one common neighbor, necessarily in S_{i+2}; the reverse argument gives a bijection. Ports in the same or consecutive groups of the original pentagon cannot be adjacent (a triangle or a square would result). Let π be the product of the five matching bijections in pentagram order. Changing the starting point conjugates it; reversing order replaces it up to conjugacy by its inverse.

**Exact leave theorem.** Every two-coordinate projection of the remote words misses a perfect matching and otherwise has multiplicity one. The maximum number of words one can adjoin without repeating any pair is exactly f=|Fix(π)|, also the number of induced Petersen graphs containing C.
* Repeats would give a square, so projected pairs are distinct. Each port has q−1 remote neighbors (one base neighbor and two port neighbors), leaving one unused partner for every other group.
* If the two groups are neighbors along the pentagram, the missing pairs are the port edges (a common remote neighbor would give a triangle). Otherwise they are the pairs linked by the unique two-step route along the pentagram (a common remote neighbor would give a square).
* A new word must use only missing pairs. Along the five pentagram edges it is therefore forced by its first symbol, which must be a fixed point of the circuit. Every such word also satisfies the two-step restrictions, and the fixed-point words have disjoint coordinate symbols, so they can all be adjoined simultaneously.
* Any induced Petersen graph containing C has one additional vertex adjacent to each c_i; these five vertices form the complementary pentagram. Conversely a closed circuit of ports produces exactly such a Petersen graph. Distinct C or distinct fixed points should not be conflated when counting copies.

In particular the five-alphabet array completes to an orthogonal array OA(q²,5,q,2) iff π is the identity. The verifier finds f=1 for every Petersen pentagon and f=5 for every Hoffman–Singleton pentagon. For d=57 the parameters are q=55, R=2970, and f∈{0,...,53,55}; in particular 54 is not possible. This test assumes no global symmetry or group table. It does not show that degree 57 must look like degree 7.

## 3. The degree-57 remote spectrum and cycle signatures

Let W be the 0–1 matrix of remote words against the 5q ports, one chosen symbol per group, and let B be the adjacency of the remote graph. Let D be the block diagonal indicator of equal port groups. The Moore identity on the corresponding blocks gives
$$
W^{\mathsf T}W=(d-1)I+J-D-L-L^2,\quad
BW=J-W-WL,\quad B^2+B=(d-1)I+J-WW^{\mathsf T}.
$$
These also give a pentagon-rooted construction test. Take five matchings for L, the leave-prescribed q(q−1) words for W, and a symmetric loopless Boolean (d−5)-regular B. If the latter two identities hold, assembling the base pentagon, its spokes, L, W and B gives the whole Moore identity. In the port block the first identity follows from the pairwise projection and margins, and the blocks involving C follow directly from its cycle and the five port-neighbor rules.

On the subspace U of vectors summing to zero separately in each port group, WᵀW=(d−1)I−L−L². For d=57 it is positive definite there (L is 2-regular, so its eigenvalues are in [−2,2]). The spectrum of B on WU is that of −I−L on U, by the middle equation. The group-constant subspace maps under W to the one-dimensional constant space; its B eigenvalue is 52. The orthogonal complement of im W has dimension 2699 and eigenvalues 7 and −8 by the last identity, of multiplicities 1454 and 1245: the trace on WU is −270 (L on the group constants is a pentagon, so both traces of L are zero), the constant-space trace is 52, and the full B trace is zero.

In particular the spectrum of the 2970-vertex remote graph recovers the full cycle type of π: strip the indicated three terms from the spectrum, shift the eigenvalues back, and restore the pentagon spectrum on the group constants to get the spectrum of L. That graph is a disjoint union of cycles of lengths 5 times the circuit lengths of π. Its length counts follow successively from the trace moments, subtracting walks contributed by shorter cycles and the walks already counted on an infinite line.

Two especially simple tests require only cycle counts. If c_j(B) counts undirected simple cycles of length j in the remote graph, then
$$
c_5(B)=36,383,149-f,qquad
c_6(B)=1,518,993,850+5f.
$$
For the first, tr(L^5)=10f is the only term depending on π in tr(−I−L)^5, since tr(L^2)=2·275, tr(L^4)=6·275, and tr(L)=tr(L^3)=0. The group-constant pentagon contributes −265 to the signed fifth moment, including its ten winding walks; subtract that entire trace. For the sixth moment tr(L^6)=20·275, so only 6tr(L^5)=60f varies. The group-constant pentagon contributes 765, again including winding. Subtract the 52-regular tree contribution to tr(B^6), namely 2970·(5·52³−6·52²+2·52), obtained from the five length-six Dyck paths. Girth at least five ensures every remaining walk is a rooted oriented simple cycle. Hence c_6+5c_5 is constant across all pentagon charts. These are conditional identities and not a construction or a nonexistence proof.


### Recovering more cycles from the same permutation

The combined invariant is c₆(B)+5c₅(B)=1,700,909,595. The nonbacktracking trace also gives three more exact counts:

| length j | cⱼ(B) |
|---:|---:|
| 5 | 36,383,149 − f |
| 6 | 1,518,993,850 + 5f |
| 7 | 64,055,016,575 + 235f |
| 8 | 2,859,970,044,800 − 1,460f |
| 9 | 129,672,899,664,275 − 32,105f |

For the [regular Ihara–Bass identity](https://drops.dagstuhl.de/entities/document/10.4230/LIPIcs.FSTTCS.2017.46), put p₀(x)=2, p₁(x)=x and pⱼ=x pⱼ₋₁−51 pⱼ₋₂. Sum pⱼ over the spectrum of B and add 74,250·(1+(−1)^j) to obtain the directed cyclically nonbacktracking trace. The correction is m−n, with n=2,970 and m=2,970·52/2, for each of the extra roots ±1. On WU, use pⱼ(−1−L). For k≤9 the centered L moment is 270·binom(k,k/2) if k is even; it is 10(f−1)·binom(k,(k−5)/2) if k is odd, treating negative lower indices as zero. These are zero-displacement and ±5-displacement walks on the port cycles, minus the group-constant pentagon. A cyclically nonbacktracking closed walk of length less than ten in a graph of girth five is simple: a repeat splits it into two closed nonbacktracking parts, each containing a cycle of length at least five. Divide the trace by 2j. Run `node nonbacktracking.js` for the integer arithmetic replay.

### The near-Petersen count is a defect detector

For each fixed pentagon C there are exactly **5(q−f)** induced Petersen-minus-edge copies containing C that are missing a complementary pentagram edge and exactly **5(q−f)** missing a spoke.

* Missing complementary edge: choose one of the five positions, start at the port on one specified side, and follow the other four matchings. The final slot gives the absent edge precisely when the initial slot is nonfixed. These five ports and C induce the desired graph because the only possible port edges are the specified matchings.
* Missing spoke at group i: choose a start slot in the first of the four retained groups and follow the three matchings around the side avoiding i. The two end ports are consecutive in the original pentagon. They are nonadjacent, and their unique common neighbor is either the closing port in group i or a remote vertex, by the leave theorem. The former corresponds to a fixed slot; the latter replaces the missing port in the near-copy. The remote vertex cannot meet either interior port because that would make a triangle with an end port. Thus there are no extra induced edges.
* Conversely the deleted edge is specified by the two degree-two vertices; adding it gives the Petersen graph. Relative to C, the missing edge is either a spoke or a complementary edge. In either case the retained matching path and the missing position recover the construction without multiplicity.

Thus at degree 57 any nonidentity holonomy requires **at least 20** such induced near-copies containing that pentagon, since a permutation cannot move only one slot. Globally, if P counts induced Petersen graphs, each full Petersen contributes 12 pentagons and each near-copy contributes eight. Hence the near-copy count is 15(P_max−P), where P_max=q·(number of pentagons)/12. Degree 57 would give P_max=266,266,000, agreeing with the independently published [percolation bound](https://ajc.maths.uq.edu.au/pdf/93/ajc_v93_p060.pdf#page=24). This is conditional, not a claim that a degree-57 Moore graph exists.

## 4. Ordinary tournament responses at three midpoints

Orient pair (i,j) with i<j forward except at a set bit, indexing lexicographically from bit 0. Direct permutation counts in the verifier give these physical one-arc pairs:

| n | masks | ordinary Hamiltonian path counts | midpoint |
|---|---|---|---|
| 5 | 4, 260 | 5, 9 | 7 |
| 6 | 20, 28 | 19, 23 | 21 |
| 8 | 101879249, 101879257 | 639, 641 | 640 |

The first two flip across forbidden *odd* counts with a four-unit jump. At the 640 chart the jump is two and the two odd endpoints are both realized. Thus topological radius-two counts, local binary words, and ordinary tournament path counts can share labels without having the same admissibility constraints. No inference about Chan–Pak or the degree-57 existence question follows merely from the numerical equality.

Prior repo threads: [aliquot dyadic scaling](../near_perfect_dyadic_scaling_20261130/README.md), [pentagon vs marked tournament cycles](../moore57_metagraph_seams_20261124/moore-tournament-holonomy.md), [one-arc and contact-trade view](../moore_rooted_trade_fibonacci_20261130/README.md). Run with python3 verify.py.

The [orientation-character census](../moore_even_odd_pentagon_20261202/TILES.md) recovers the local fixed-point count from the number of orientation-even disjoint-pentagon partners. [All labelled contact marginals](../moore_even_odd_pentagon_20261202/CONTACTS.md) and the [parity of partial boundary layers](../moore_even_odd_pentagon_20261202/LAYERS.md) use the same five matchings.
