# Octahedral Pollock through the 49/55 square and the 294-wide lift

Use O(u)=(2u³+u)/3, with zero padding if needed. This extends the [golden packing](../golden_square_packing_index_55_20261203/README.md), its [42-fold scale-up](../golden_105_210_pell_packing_20261204/README.md), the [adaptive paired centers](../pollock_adaptive_centers_20261203/README.md), and the [two-row report](../pollock_report_run_pair_ports_20261204/README.md). The representation-only prefix and the unconditional analytic cutoff are unchanged. Brady's [seven-term theorem](https://arxiv.org/abs/1509.04316) is a large-height result; the gap is not closed here.

## Two different holes, and a literal modular repair

In the old packing, the holes among the 55 addresses of a 7×7 square are six consecutive addresses. Translating by six unit cells in the first direction gives disjoint hole sets, so two phases cover all 55 addresses. On the 42-fold lift, addresses may be written as the two residues modulo 42 and the old quotient address of the block containing the cell. The corresponding translation is 252 in the first direction. This is a geometric cover, not yet an octahedral representation.

For the actual octahedral singleton the numbers of target residues hit are
    modulus        49   55   294
    singleton      35   21   210.
Modulo 7 the values are {0,1,2,5,6}; modulo 5, {0,1,4}; modulo 11, {0,1,3,5,6,8,10}. Every nonempty fiber at p>3 has a simple preimage: if a root is double, the third root is rational and simple, because the depressed cubic with a nonzero linear coefficient has no triple root. Thus 5·7=35 residues lift at modulus 49, 3·7=21 combine at modulus 55, and 6·35=210 combine at modulus 294. The map O(3y)=18y³+y is bijective at all powers of 2 and 3; at the other primes the factor 3 is invertible, so CRT can be applied using that one parametrization.

An actual reflected pair realizes the necessary translations without spending another slot:
    O(c+x)+O(c−x)=2O(c)+4c x².
For 49 and 294 use c=3, x∈{0,1}, giving shifts 0 and 12. The missing mod-7 residues {3,4} and their translate by 12 are disjoint, so the two choices work at every modulus supported on {2,3,7}, by lifting a simple root for the chosen offset at 7 and using the bijective map at 2,3. For 55 use c=12, x∈{0,1,2,5}, giving shifts {0,48,27,45} mod 55. The union covers all 55 by the direct 55-residue check; simple-root lifting and CRT extend it to arbitrary powers of 5 and 11. Four shifts are optimal even if arbitrary shifts are allowed: each fixed residue mod 5 must receive at least two translates, because one contributes just seven residues mod 11. Each translate addresses only three rows mod 5; three translates give only nine row incidences, fewer than ten. Among fixed-center reflected-pair banks with x≥0, offsets up through 4 never suffice (test c mod 55); offset 5 is necessary and the displayed bank attains it. Every pair has positive indices. Finite singleton searches for exactly these banks show the least sufficient positive caps 47, 45, 488 at 49,55,294 respectively. No bound on a global exact residual follows from modular coverage.

There is one common positive pair bank for *all three* moduli and all their prime-power extensions. At modulus 385=5·7·11, test the 105 singleton image classes against shifted copies by 4c x². The least possible maximum offset for one fixed center is **16**: for each c mod 385 the full 0≤x≤15 bank fails, and at c=79 the eight offsets {2,3,4,7,9,12,14,16} cover. All pair indices are positive since 79>16. The same offsets and center work at any modulus supported on {2,3,5,7,11}: the test at 385 handles the three nonbijective primes simultaneously, they lift through simple roots, and 2,3 use O(3y). This uses only one movable pair and the singleton, not an extra summand. In particular the simultaneous modulus lcm(49,55,294)=16170 has singleton image size 4410, and this bank covers it exactly at the residue level. Replay: test c=0,...,384 and all x=0,...,15 by shifting the 105-residue set; then verify the displayed c=79 bank.

## The 294-wide box really constrains three squares

Use absolute offsets at most 147 (signs do not distinguish the two members of a reflected pair). This is the square-grid-side comparison, not a claim that the quotient forces a particular ternary radius. Mark which r pass the unrestricted Gauss–Legendre condition (not of the form 4^a(8b+7)), then enumerate x²+y²+z² with |x|,|y|≤147. The third-axis cap controls the first admissible miss:
    third cap     147     152     160      294
    first miss  30592   30720   35008    56512.
The first miss at cap 147 is 30592=64·478. The only sorted nonnegative square triples for 478 are (1,6,21),(6,9,19); multiplying by 8 shows why the third axis must reach at least 152. The next miss 30720=1024·30 needs (32,64,160), since (1,2,5) is the only sorted triple for 30. Divisibility by 4 forces all three square coordinates to be even, so the first obstruction survives every dyadic scaling. Keep both in-plane axes unchanged and allow cap 160: every admissible r through 35007 fits. In particular the certified contiguous admissible range grows by over 14 percent from 30591. An entirely uniform box of radius 294 has first admissible miss 122368=4·30592.

The correction gives **actual seven-term families**, not just residues. For any integer t≥1, choose center c=161t and singleton O(1)=1. Every Gauss–Legendre-admissible r≤35007 gives
    N=6O(161t)+1+644t³r
by using the three reflected pairs at offsets tx,ty,tz, with x,y≤147 and z≤160. All seven indices are positive. At t=1 the first repaired residual uses indices 113,209,89,233,9,313,1. On dyadic t, no offsets of absolute value at most 147t can realize r=30592 in these same three pairs and with the same singleton, by compulsory divisibility of the square coordinates. These are unbounded explicit rails, not a proof for all N or an optimized analytic bound.

## A stricter port result at the requested heights

The respective minimum positive-term counts at 49,55,294 are **6,7,3**, attained by 44+5·1, 44+6+5·1, and 231+44+19. A seven-slot successor path through every height 49,...,294 can minimize resets when it must keep a prescribed number of positive row occurrences between adjacent heights. Extending the inherited report DP to tuple ports gives
    positive rows retained     2   3   4   5   6
    minimum resets             1   9  40  95 144.
For three rows an optimum uses resets after 55,61,68,73,79,86,206,231,292; only 61,73,79,86,206,231 are already forced by the corresponding adjacent pair considered in isolation. Thus picking locally compatible pairs does not by itself give a coherent path. Enumerate sorted seven-tuples of indices with zeros and retain each positive multi-port with minimal DP cost; tuple containment uses multiplicity.

For a separate large-range proof use the [four-term residual certificate](../pollock_sparse_scale_primes_20261204/README.md): all residuals in [65,285,684,2,000,000,000,000] are four-term. An arbitrary input of seven positive terms at n has a three-row port whose successor residual is at least 4n/7+1, by choosing its three smallest rows. It is at most n−2. Hence every such input admits a seven-slot successor retaining three positives for 114,249,944≤n≤2,000,000,000,002. Similarly any eight-positive-term input can be compressed to at most seven with three retained positives, at the same height, for 104,457,093≤n≤2,000,000,000,003 (residual at least 5n/8 and at most n−3). Independently, retaining three ones gives a single coherent path from 65,285,687 through 2,000,000,000,003. These extend the two-row result in retained arity, not in its farthest certified endpoint.

## Short replays

Box test: mark possible sums in a Boolean array by the three nested loops 0≤x≤y≤147, 0≤z≤R (or x,y,z≤294 for the doubled cube). Scan the array, dropping every 4-power factor from each unmarked integer, and stop at the first integer with remaining residue other than 7 mod 8. For 478 and 30 use the same loops with no cap other than the norm.

Port test: enumerate all sorted q-tuples of indices with total O-value n using the bound q·O(first)≤n at each recursive choice. At each height n, for each tuple take the lesser of one plus the preceding optimum and the lowest preceding report of a shared positive port. Store its cost at each of its ports; also keep the smallest cost over all tuples. Start all costs at zero at 49. No search requires assumptions about heights above 294.

Local bank test: form O(1),...,O(3m) for m=49,55,294, reduce modulo m, and translate the resulting residue set by each listed shift. Scan the singleton indices in increasing order and stop when every residue has appeared. To rule out max offset 4 at 55, repeat for each c=0,...,54 with x=0,...,4.
