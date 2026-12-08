# The 2,3,5,11 quadruple: an eleven-clock with a twelve-point pairing geometry

This builds on the [four-base Schanuel note](../schanuel_two_clocks_and_log_moments_20261208/TWO-CLOCKS.md), the [Monster 95 and 79 analysis](../pollock_95_79_monster_frobenius_20261208/README.md), and the [Petersen torsion and Ogg-prime work](../petersen_torsion_ogg_prime_roles_20261208/README.md). The group-theoretic quadruple is more than four prime divisors. It is the full prime support of a working chain of subgroups:
\[
 |\mathrm{PSL}_2(11)|=660=2^2\cdot3\cdot5\cdot11,\quad
 |M_{11}|=12\cdot660,\quad |M_{12}|=12^2\cdot660 .
\]
The Monster really has a subgroup \((\mathrm{PSL}_2(11)\times M_{12}):2\) ([Dietrich–Lee–Pisani–Popiel, §6.5](https://users.monash.edu/~heikod/files/monster_subs_const.pdf#page=21)); the Baby Monster has a maximal \(M_{11}\) ([Wilson](https://webspace.maths.qmul.ac.uk/r.a.wilson/pubs_files/bmsumweb.pdf)). Thus the earlier \(A_5\) alphabet \(2,3,5\) admits a genuine enlargement by 11, not merely divisibility of the full group order. The Monster also has a different extension of the alphabet using \(A_7\), with support \(2,3,5,7\), in the same construction paper §6.6. That is a different subgroup and action. Neither is a consequence of the prime-log resonance restriction.

## Mark the order-11 element, then ask which Baby Monsters see it

Fix an order-11 element \(g\) commuting with a Monster \(2A\) involution \(z\); choose it as the unique order-11 lift of a Baby Monster \(11A\) in \(H=C_M(z)=2.B\). The [Monster ATLAS](https://brauer.maths.qmul.ac.uk/Atlas/v3/spor/M/) gives \(|C_M(g)|=1045440=11\cdot|M_{12}|\). The subgroup above supplies the direct product \(C_{11}\times M_{12}\) inside it, so it is the whole centralizer. The [Baby Monster ATLAS](https://brauer.maths.qmul.ac.uk/Atlas/v3/spor/B/) gives centralizer order \(1320=11\cdot120\), for \(C_{11}\times S_5\) (see also [Breuer's character-table verification](https://www.math.rwth-aachen.de/~Thomas.Breuer/ctbllib/htm/ctblbm.htm)). The lift has centralizer order \(2640\) in \(H\): each element in the quotient centralizer preserves the unique order-11 lift.

All Monster \(2A\) involutions commuting with \(g\) are in one \(C_M(g)\)-orbit. Indeed \(H\) has a single order-11 class by the Baby class and the unique-lift property. If a Monster conjugator takes \(z\) to \(z'\) commuting with \(g\), first correct the conjugate of \(g\) inside \(C_M(z')\) using that single class. Thus there are exactly
\[
 \frac{1045440}{2640}=396
\]
such involutions. They lie in the \(M_{12}\) factor, and are its fixed-point-free involutions in its 12-point action, by the orbit size 396 and the [ATLAS cycle shapes](https://brauer.maths.qmul.ac.uk/Atlas/v3/permrep/M12G1-p12bB0) (the other involution class has size 495 and four fixed points). This means the Baby marker is literally a perfect pairing of twelve positions, with a restriction: not every perfect pairing is Mathieu.

The index \(396\) contrasts with the earlier order-19 case: then \(M_{12}\) is replaced by \(A_5\) and the orbit is the 15 double transpositions, or the 15 Petersen edges. At 11 the same degree-six perspective is present *inside* each pairing. Its stabilizer in \(M_{12}\) is \(C_2\times S_5\) (e.g. [Conway–Sloane's pairing classification](https://neilsloane.com/doc/Me185.pdf)); the quotient \(S_5\) acts on the six pairs. The action is faithful since its kernel would come from a normal 2-subgroup of \(S_5\). An order-three element commuting with the pairing cannot fix a pair: the number of fixed sites on twelve is even, divisible by three, and at most four by sharp 5-transitivity. So the degree-six \(S_5\) action is transitive (the only other faithful possibility would include a fixed point, since \(A_5\) needs an orbit of size at least five). Its point stabilizer has order 20 and is the normalizer of a Sylow 5-group, identifying the six-pair action with the projective \(\mathrm{PGL}_2(5)\) action. The even subgroup is the old degree-six \(A_5\) view; it is not the same action as that on all twelve positions.

## The exact local repair law: 36, 4, then unique or impossible

Among the 396 allowed pairings:
- any one named pair lies in **36** completions;
- any two disjoint named pairs lie in **4** completions;
- any three disjoint named pairs lie in at most one, and exactly **7920** of the **13860** triples of disjoint pairs occur.

The first numbers follow by sharp transitivity on four ordered sites and double counting: \(396\cdot6/\binom{12}2\) and \(396\binom62/(3\binom{12}4)\). Distinct involutions sharing three named pairs would agree on six sites, forbidden by sharp 5-transitivity. Thus the third count is \(396\binom63\), exactly the order of \(M_{11}\) as a number; no regular \(M_{11}\) action on it is asserted here.

Fix two disjoint named pairs, leaving eight sites. The four allowed completions are four edge-disjoint perfect matchings on those sites (any overlap would fix a third pair). The pointwise stabilizer of the four named sites is the quaternion group \(Q_8\), regular on the other eight, as in [Bailey–Bray's explicit model](https://webspace.maths.qmul.ac.uk/j.n.bray/Papers/DecM12/DecM12o.pdf). So the union is a degree-four Cayley graph of \(Q_8\). An inverse-closed connection set of size four must be two inverse pairs, omitting the unique involution and the third inverse pair. The two cosets of the omitted order-four cyclic subgroup give **\(K_{4,4}\)**. This is a different exact geometry from the earlier [Petersen \(K_{3,3}\) repair ports](../petersen_pollock_chanpak_20261208/POLLOCK-PORTS.md).

The replay shows the four factors split into **two orbits of size two** under \(Q_8\), for pins \((1,2),(3,4)\), hence for every two pins by transitivity. The central quaternion involution gives a fifth, invariant antipodal matching on the eight sites. It joins pairs *within* the colour classes and is **not** an allowed completion. Adjoin it as a marked control and the old \(1+2+2\) pattern is literal: one distinguished forbidden completion, two pairs of legal ones.

## The other 396 is the same action, not a coincident division

In the standard \(M_{12}\) action the six-subsets have a Witt hexad orbit of size 132 and a nonhexad orbit of size 792, both closed under complement ([Decoding \(M_{12}\)](https://webspace.maths.qmul.ac.uk/j.n.bray/Papers/DecM12/DecM12o.pdf)). For the standard fixed-point-free involution
\[
 (1\,10)(2\,5)(3\,7)(4\,8)(6\,9)(11\,12)
\]
its whole centralizer fixes the unordered complementary pair whose first half is \(\{1,3,4,5,6,11\}\). The involution swaps the two halves. The replay establishes that this half is in the orbit of 792, so its unordered complementary pair has orbit 396. The two stabilizers both have size 240, and one contains the other, so they coincide. Hence the two 396-element \(M_{12}\) sets are **equivariantly bijective**. Compare the earlier Golay-octad and paired-complement work: a pairing and a complementary two-sheet division carry distinct visible data, but in this specific Mathieu orbit either view determines the other through its stabilizer.

The useful contrast with Schanuel is exact. Prime labels alone tell you which quantities may be observed; subgroup and stabilizer data tell you which marks can be completed together. In the four-base digit problem the bad triples obey a partial Steiner condition for a completely different reason (six exponentials); no group classification of those triples is asserted.
