# Synchronized basin selectors from 998001: one repetition count, independently chosen outcomes

This extends the [period and carry proof](../decimal_998001_digit_power_period_carry_20261209/README.md), its [missing transition graph](../decimal_998001_cube_carry_graph_20261209/README.md), and the [digit–tournament moment register](../digit_cubes_tournament_moment_register_20261208/README.md). The new point is to choose a *common* repetition count, not to select each word independently. Here digit cubes are the sum of cubes of individual decimal digits, not the arithmetic cube of a block or denominator.

## 1. Same repetition count, both cube cycles selected, even on a prescribed progression

Let U,V be the ordinary decimal period words of 1/998001 and 1/997002999. A notation such as U^q denotes word repetition, not an arithmetic power. Let C be decimal digit cubing. The period theorem gives
\[
S=C(U)=605530,\qquad T=C(V)=606285001.
\]
For the first word use U^q. For the second use V^q followed by a prefix of V of zero, three or six 3-digit blocks. The prefix contributions to the first digit-cube iterate are respectively w=0,1,245 (the first blocks are 000,000,001,003,006,010). The two first iterates are exactly Sq and Tq+w. Thus the three suffix guards are real prefix integers, not formal additives. Denote any two positive periodic points by R,R'. Then:

**Selector theorem.** For any modulus m>=1 and any repetition-count residue r compatible with R modulo gcd(m,3), one can explicitly choose arbitrarily large q≡r mod m and one of the three prefix guards so that U^q and V^q+that prefix have entered the specified basins after at most three digit-cube iterations. The notation for the second word here means append, not add. In particular every ordered pair of the [nine classical positive attractors](https://www.fq.math.ca/Scanned/39-5/grundman.pdf) is selectable with one common q. For the square word the residue condition is necessary since C(n)≡n mod3 and S≡1 mod3.

### Proof: separate height, common congruence and carry

Insert small integers u at mutually distant decimal positions inside q, far above any preassigned suffix. Products by S and T then have disjoint blocks. Consequently their second-iterate response vectors add:
\[
v(u)=(C(Su),C(Tu)).
\]
This is exact positional packing, even though digit cubing is not additive for two ordinary integers with overlapping digits. The three physical inserts 4,53,5 give
\[
L=(97,334),\quad H=(1520,368),\quad Z=(719,377).
\]
Their lattice has index 3 and is the whole lattice Lambda={(x,y):x=y mod3}. Explicitly, \(D=\det(H,L)=471984=3J,\ J=157328\), and \(\det(Z,L)=203577\), coprime to D after dividing each by 3. Hence Z generates the quotient Lambda/<H,L> of order J. For any X in Lambda pick the unique 0<=b<J satisfying
\[
b\equiv137227\,\det(X,L)/3\pmod J.
\]
Then X−bZ has integral H,L coordinates by the quotient calculation; once X is sufficiently deep in the cone, they are nonnegative. The bounded bZ cost proves a saturation statement without assuming a Hilbert basis. Both ray ratios straddle the closed interval [0.4,4]. Multiplying one desired image R or R' by powers of ten puts their ratio in that interval; multiplying both further by powers of ten makes both coordinates arbitrarily deep. These operations do not change the next digit-cube values of the images.

For the smooth part of m (its 2- and 5-primary part), put a fixed low suffix q0 in the desired residue. Keep all insert products above Sq0 and Tq0+w. The low pair contributes \(G=(C(Sq0),C(Tq0+w))\) to the second iterates. Choose w≡R'−R mod3 using the three legal prefixes. The desired scaled pair less G is then in Lambda. Prescribing any positive leading block of q is possible as well: include its fixed response as another offset, and put it above all other blocks after construction, in a position with base-10 residue 1 modulo the coprime part of m.

Write m_c for the remaining part of m coprime to ten. Keep two copies of JZ and m_c−1 copies of L in reserve; any fixed reserve can be subtracted before moving sufficiently deep into the cone. Put all inserts initially at high positions with powers of ten congruent to 1 modulo m_c. The exact response trade
\[
157328Z=67859H+102816L
\]
changes the sum of the *unscaled input blocks* by 3 modulo 9 in one direction (−3 in the reverse). Use up to two of the reserved exchanges to put the repetition count in the correct class modulo gcd(m_c,9). This is legal because modulo 3 the desired R already fixes q. Then shift a chosen number of reserved L inserts (u=4) onto still-vacant positions with powers of ten congruent to 10 modulo m_c. Each changes the repetition count by 36 mod m_c; gcd(36,m_c)=gcd(9,m_c), so all remaining residues are accessible. Choose shifted and unshifted slots far apart. These operations spend **no** response budget and preserve the already-installed smooth suffix. The positions can grow arbitrarily. The resulting second iterates are the chosen 10^iR,10^jR', and the third iterates are their cyclic successors. This proves the selector with an explicit sequence of repairs rather than a basin-density assumption.

## 2. A multiplier-cone lemma and a 49-case exact atlas

For two arbitrary integer multipliers and exponent reads e,f, use each physical u to make the vector (F_e(Su),F_f(Tu)). A finite bank spanning its full compatibility lattice and a two-dimensional cone with endpoint slope ratio >10 suffices for all two-coordinate positive targets, up to trailing-zero rescaling and a bounded phase guard that solves the lattice congruence. Proof: pick a slope interval of ratio 10 strictly inside the cone. In the finite quotient of the lattice by the two extreme generators, choose one nonnegative representative per class using orders of the residue classes to avoid negative coefficients. The finitely many representatives have bounded size. Far enough in the interior, subtracting one leaves nonnegative integer coefficients on the extreme rays. This parallels familiar [affine-semigroup saturation](https://arxiv.org/abs/math/0101116), but the physical operation is a no-overlap packing of multiplicative digit responses.

At every pair of exponents e,f in {2,...,8} apply this to
\[
S_e=300\sum_{d=0}^9d^e-F_e(998),\qquad
T_f=998\cdot300\sum_{d=0}^9d^f+1.
\]
The exact replay uses only u<=1000 for its bank. In all 49 cases the slope-ratio exceeds 10; the narrowest is the two-square-read case (ratio >11). The compatibility lattice is all of Z² if either exponent is even, and exactly x=y mod3 if both are odd. The upper index certificates are the gcds of the two-column determinants, computed over integers (by Smith/Hermite elimination the gcd is the index). The lower index in the odd case follows directly from decimal digits d^e=d mod3 for odd e, and S_e,T_f=1 mod3 then. For two odd exponents the three legal cube-word prefixes contribute 0,1, and \(2+3^f+6^f\), which again hit all mod3 classes both before and after the second odd read. In the other cases use the empty prefix on both rails. This proves **every pair of positive periodic basins in each of the 49 exponent pairs** can be selected with the same repetition count in at most three iterations, even when the two powers differ. Finiteness of the periodic trapping interval in any fixed exponent is elementary by digit-length growth. No claim of the progression enhancement for all 49 pairs is needed; the proof of that enhancement above uses the explicit cube neutral trade.

## 3. Two different additive outcomes at the same digit response, with exact family constructions

The neutral trade gives two distinct integer macro-blocks A,B whose multiplications by S and T have identical cube sums. Build one macro-block with J isolated copies of 5 and the other with 67859 isolated copies of 53 plus 102816 isolated copies of 4. Use the same suitably spaced slots, with positions multiples of a common period if a modulus is needed; distinctness already follows because the values differ mod9. Then copy either macro-block into each of N disjoint padded super-slots. All 2^N resulting q have exactly the same response pair. Choosing complementary choices coordinatewise exhibits a common integer sum with precisely 2^N ordered representations within this family: each slot has sum A+B and is carry-free into its neighbors.

There is also a selectable *opposite* additive structure with the same response. Take an odd prime p and N=2 ceil(log2 p) super-slots. Encode x and the least residue of x² mod p in the two binary chunks of the slots, choosing A/B as 0/1. The p resulting integers form a Sidon set. If two sums agree, padded base uniqueness forces equal coordinatewise sums of binary choices. Thus the corresponding x+y and x²+y² agree modulo p. Since 2 is invertible, xy agrees as well; the unordered pair is determined by its quadratic polynomial, including repeated summands. This is a family of arbitrary cardinality at one response pair per chosen family, built *inside* a much larger high-representation fibre. It shows exactly how to fuse moment-preservation with an additive set rather than treating high multiplicity as a dead end. The widths are huge and no density or resolution of Erdős #40 follows.

## 4. Working survey: which technique carries which information

| Repo strand | Transfer actually available here, or precisely what to try |
|---|---|
| [Reciprocal missing blocks and two-edit graph](../decimal_998001_cube_carry_graph_20261209/README.md) | Supplies period totals and the actual three prefix guards; the two marked edits are not replaced by a frequency heuristic. Next vary the starting alignment of both guards with fixed simultaneous targets. |
| [1024 vs 1000 and repunit synchronization](../decimal_2047_dual_repunit_20261208/README.md) | Separate block base from ordinary digit base. Change a denominator only after deriving its analogue of S,T and recomputing the small response cone. |
| [Ferrers endpoints at 8 and 9](../squaresum_ferrers_three_bit_port_lift_20261209/README.md) | Both constructions select structural marks first and pay for a carry only at a seam. Here suffixes and phase moves are exact; in Ferrers the optional mark is the unit Zeckendorf bit of the sum. |
| [Aliquot-20 / base-9](../aliquot20_base9_tournament_phase_decoder_20261209/README.md) | Contrast affine phase rotation (single full cycle at each dyadic depth) with this conditional residue repair. Both preserve a physical address rather than merely its report. |
| [Aliquot 343 and square sums](../session82_decimal_aliquot_square_sum_20261028/SQUARE_SIGMA_EDGES.md) | The kernel there is parity of prime exponents; here it is a rank-two response lattice. Both separate which linear relation to solve from how to realize nonnegative physical inputs. |
| [Golden norm and prime exponent boxes](../zeckendorf_ferrers_three_carries_and_golden_norm_fibers_20261208.md) | Ideal allocations and the digital cone both supply finite quotient representatives before allocating magnitude. Next test digit constraints on explicit norm-rail generators, without borrowing density of the full integer grid. |
| [Rule 30 local memory](../rule30_order5_cube_order6_reflection_20261209/README.md) | A complete window resolves the reciprocal phase; a moment loses phase. Use the neutral exchange and then a conditional shift, rather than requiring the whole window to stay attached at every step. |
| [Integer-width budgets for Erdős #40](../erdos40_moving_carry_frontier_power_width_20261208.md) | Section 3 gives a physical carry-free fibre with both a sharp exponential representation count and a thin Sidon subset. Density needs control of the absolute widths of the packet, not more moment statistics. |
| [Tournament digit-moment register](../digit_cubes_tournament_moment_register_20261208/README.md) | Both allow a fixed read while changing a position or a subordinate count. The present additive operation works on the *second digit-power response*; tournament joins still multiply their path counts. A promising transplant is to check two actual additive seam moves for a cone and a neutral trade, rather than enlarging the multiplicative bank. |
| [Square-sum odd sheet and Chan–Pak cube](../square_sum_odd_sheet_seam_and_chanpak_cube_selector_20261209.md) | That construction has a programmable signed third interaction. The present method identifies two extra obligations a positive solver would need: a bounded coset representative and two response slopes straddling the absolute target. |
| [Jacobian-one Collatz charts](../collatz_jacobian_lift_and_normalized_height_20261209.md) | Positional decoupling here is exact because inserted product supports are disjoint. For Collatz the carry depends on earlier branch words; the usable transplant would be a family of branches with fixed boundary carry, not a claim from comparable modular clocks. |
| [Short GRH prime window](../grh_overnight_short_prime_window_20261209/README.md) | Packed product digits separate by exact support. Prime windows have a known diagonal and an unknown signed overlap, so the counterpart of the neutral digit trade would be an arithmetic pairing controlling overlap, not a re-use of this semigroup. |
| [Torsion-mark prime-pair reader](../tournament_selective_phase_and_prime_pair_reader_20261209/README.md) | Two cubic routes determine a pair coefficient while ignoring individual orientation. Here three guards repair only a ternary class, and the null trade repairs only mod9; neither asks to reconstruct the ignored orientation or entire digits. |
| [Farey and Pell](../ford_farey_ferrers_harmonic_eleven_20261208.md) | Determinants pick the finite residue quotient. Unlike Ford neighbors the two cone generators need not be unimodular: bounded positive representatives explicitly bridge the index 157328. |
| [Absolute arithmetic ordered jets](../ordered_overlap_jet_lattice_nonvanishing_20261209.md) | Preserve the actual input shared by both readers. The digital lattice is only a simulacrum of local comparison; another worthwhile control is to ask which overlap coefficients survive *one* chosen shared packet, not independent packets. |

Run node replay.js for integer arithmetic cone certificates for all 49 entries, 81 cubic cycle-pair constructions and 567 selected progression checks. The arithmetic replay produces compact counts and checks the exact target responses; the disjoint-position proof turns them into literal repetition counts without storing the huge repeated decimals.
