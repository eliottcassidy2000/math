# Frankl 161: the four-active matching cannot have two empty tight banks

**Conditional branch exclusion.** In the stabilized, no-triple, antichain-normalized branch with a seven-edge tight direction x, exactly three tight points x,y,z, and two split degree-77 projected witnesses u,v, suppose y and z both vary on the seven x-edge bases. If the four active exterior points form two disjoint witness edges, the y- and z-basis families cannot both have only the empty inactive trace. The argument bounds the degree of each of y,z in the x-free family by 17, against a necessary 26. It does not exclude matching cases with nonempty inactive banks or give a new universal lower bound.

Use the [original lift budget](frankl161_original_lift_budget_five_active_exclusion_erdos_20261211.md), the [split absorbers](frankl161_split_witness_absorbers_erdos_20261211.md), and the analogous [claw shadow](frankl161_claw_both_multibank_marked_shadow_erdos_20261212.md). Let H and L be the x-deleted x-bearing and x-free families, respectively. Their sizes are 80 and 81. Their intersection consists of the seven complete x-edge bases; only three of these bear witnesses, with tags u, v, uv, and all three contain both y,z. The other four have the cube or strip tight traces. H is an upper ideal of H∪L and H∨L⊆H.

## The charge on H

Let T be the set of four active matching vertices and I the rest of the exterior (all marks x,y,z,u,v erased). Call the two disjoint edges e,f. They force three exterior masks e,f,T in the tight trace 00 of H, each with witness tags u,v,uv. These nine rows have inactive trace empty.

Under the two-clean-banks hypothesis, every y- or z-basis is disjoint from I, the witnesses and the other tight marks. Its active part has size at least three because its full rank is at least four. The intersection of the active parts is empty for each basis family, so each of the four active co-singletons must occur in each family. Joining these co-singletons to either of the matching edges they contain, or to T, supplies all five active masks of size at least three with all three witness tags in each of the tight traces 10 and 01. For 11, use two bases with the same active co-singleton, or join with T. Thus there are 15 paid H rows per nonzero tight trace, and 54 paid witness packets in all, each with empty inactive trace.

The n shell rows of H have inactive trace equal to I or an inactive co-singleton. Since |I|=n−9≥6, none overlaps these 54 packets. The four witness-free complete edge bases are also separate from both shell and packets. Thus at most
\[
B=80-(n+58)=22-n
\]
rows of H remain unpaid. This already excludes n>22. At most n−1 shell rows, 30 packets, three of the four witness-free bases, and B unpaid rows contain y. The bound on the bases is the cube/strip trace count. Hence
\[
\deg_H(y)\le(n-1)+30+3+(22-n)=54,\qquad \deg_L(y)\ge26.
\]

## The shadow on L

Every L row containing y has a y-basis as a subset, so it has at least three active points and contains an entire matching edge. If this L row contains a witness, it lies above the corresponding tagged 00 edge in H. By the upper ideal property it belongs to H∩L, so there are at most the three known tagged exceptions.

Consider now witness-free L rows containing y. At empty inactive trace there are at most ten: the five possible active masks times the two tight traces 10 and 11. At any nonempty inactive trace, each such row A produces both H rows A+u and A+v by joining to the already paid 00 edges whose active vertices lie in A. These two copies preserve A's entire inactive, active and tight data. Distinct A therefore give disjoint pairs, unlike a count that tracks only degrees.

Neither copy can be a paid witness packet (its inactive trace is nonempty) or a paid witness-free base. A copy can lie in the shell only if it is the co-singleton missing the other witness, since it bears exactly one witness. For either copy this requires the same single exceptional A with all active and inactive points and both tight marks. Discard that A once; all remaining pairs are unpaid. Thus
\[
\deg_L(y)\le 3+10+1+\lfloor B/2\rfloor\le17\quad(n\ge15),
\]
contradicting 26. No numerical optimizer or additional rank-entropy assumption is needed beyond the pinned branch inputs. The same calculation works with y and z swapped.

This is a paired-witness shadow rather than a charge on the union of all possible outputs. Keeping the two singleton tags gives an injective two-row cost that is lost if the witnesses are merged. The next case must allow one or both tight basis families to have a nonempty inactive trace.
