# Two independent fine Pell digits: five adaptive reads versus six fixed

For the [199/601 branch-blind pair](https://github.com/eliottcassidy2000/math/blob/a0da43f3f9654f248487dd25378d7e1cf18b4080/research/collatz-pell-two-blind-raw-boards-199-601-recover-branch.md), suppose the goal is the branch, e mod 25, **and both local fine exponent addresses** (at precisions 199^a and 601^b, with a,b≥2). Allow one arbitrary wrong response. In the menu of shifted evaluations at those two precisions, the sharp budget is **six fixed reads or five adaptive reads**. This differs from the [four-read no-feedback saving](collatz-folded-pell-reads-sharp-adversarial-error-and-erasure-budget.md) when only branch and e mod 25 are wanted.

## Read contract

A state consists of a coarse value c=(branch,j mod 25) and two independent fine coordinates u,v. Once c is known, any shifted read at the first prime determines u, and similarly the second gives v. The cited regular return and unit derivative give these bijections at every specified finite precision. Two different coarse values on the same branch never collide. A pair on opposite branches can collide only when their j sum equals the chosen reflection center mod 25, so it can collide for at most one of a bank of distinct centers. Given the coarse state and any one matching report, its fine coordinate is unique. Choosing shifts within retained original guards moves the center arbitrarily mod 25, since the guards are coprime to 25. Hence the at-most-six distinct centers required below can always be chosen. Independence of the two local exponent coordinates is CRT; they refer to a single admissible seed, not two independent physical orbits.

## Fixed bank

Changing only u leaves all second-prime replies unchanged, and vice versa. Correcting one wrong response therefore needs three reads at each prime. Six with all centers different suffice: same-coarse states that differ have distance at least three, while different-coarse states agree in at most one read.

## Feedback

Start with two different centers at each prime, globally four distinct centers. A pair is called consistent if its two reports are realized by any local state (coarse plus that prime's fine coordinate). It then determines that local state uniquely.

* If both pairs are consistent and their coarse states agree, recovery is already unique. A rival with the same coarse state must change both reports at at least one prime; different-coarse rivals match at most one of four.
* If one pair is inconsistent, the other pair is clean, so it supplies the coarse state. The fifth read checks the inconsistent prime with no faults remaining and gives its local fine coordinate.
* If both pairs are consistent but their coarse states disagree, one of the pairs must be clean. Thus there are at most two coarse candidates. For either candidate, the pair at the other prime has to supply exactly one truthful reply. Which one is determined by the coarse collision rule (at most one center permits collision); that reply then gives a unique fine coordinate. Any surviving two candidate full states have different coarse states and have already spent their one allowed lie. A fifth read at any new center separates them.

For the lower bound even **reveal the true coarse state** in advance. On a truthful transcript, a four-read strategy must read each local coordinate at least twice, or changing the coordinate read at most once gives an alternative state consistent with at most one lie. Thus the truthful transcript uses exactly two reads at each prime. Switch the final reply to the correct label for a different local value at that prime. The new transcript is consistent with the original state and a lie at the final read. It is equally consistent with the changed state and a lie at the earlier read of that prime. The same adaptive queries are asked because the altered reply is last. This rules out four even with the coarse state supplied.

This separation depends on the target retaining *both* fine addresses. It applies to the marked observer menu, not to ordinary unshifted reads, the existence of new prime relays, or the Collatz descent problem.
