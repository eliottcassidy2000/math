# Variable driver caps: online greedy reset, exact backwards certificate

Extend [Littlewood’s exact constant-cap reset](https://github.com/eliottcassidy2000/math/commit/02a185ea13da9ec76f3b5d90a90f6690acc79f5a) and the [capped-fold atlas](https://github.com/eliottcassidy2000/abstract-structures/commit/181f29a54ab1df0224104da552a71dcbd6a7f364). Start with the normalized possible height set I_d={d mod 2,d mod 2+2,…,d}. At time i one may choose any integer driver 0≤e_i≤C_i, where each C_i is a nonnegative integer. A fold sends h to |h−e_i|. This models a designed driver under a given cap, not a claim about finding those drivers in the prime array.

**Optimal at every prefix, even without knowing later caps.** Set b_0=d and

    b_i = f_(C_i)(b_(i−1)),       f_C(b)=max(floor(b/2), b−C).

Choose the smaller of C_i and the midpoint of the current greedy interval endpoints. After each step i the greedy set is I_(b_i). Among all feasible words through that same prefix it simultaneously has the smallest upper endpoint and smallest number of possible heights.

To see the transition, for b=2n+p with p∈{0,1}, the normalized midpoint is n+p. If accessible it maps I_b to a normalized interval with ceiling n; otherwise capping the driver yields ceiling b−C. The only cap below the current lower endpoint is C=0 with parity 1, the identity. For the lower bound, induct on the two quantities jointly. Any competitor has upper endpoint u≥b and cardinality n′≥floor(b/2)+1 before the fold. Its mapped endpoints give a new ceiling at least max(u−C,n′−1)≥f_C(b), since its diameter is 2(n′−1). If the driver is inside its interval, the image is a normalized step-two interval, so the ceiling comparison gives the required cardinality comparison too. If it lies outside, the fold is injective and cardinality cannot drop; f_C(b)≤b. This establishes both claims without assuming a competitor stays normalized.

**Exact backwards capacity.** Given a whole list C₁,…,C_r, put R_r=1 and compute in reverse

    R_(i−1) = min(2R_i+1, R_i+C_i).

The schedule can reset precisely the initial deficits d≤R₀; this follows by inverting the inequality f_C(b)≤T. The same reverse recurrence with any final ceiling T gives the largest eligible initial deficit for that ceiling. A cap zero contributes no increase. The constant-cap two-stage formula follows by taking C_i equal. This is a backward test for feasible design, not for a specified sequence of physical drivers drawn from under the caps.

**If caps may be reordered, place largest first.** For C≤D one has f_C∘f_D≤f_D∘f_C. Expand both compositions: common terms include floor(b/4) and b−C−D; both remaining terms on the left are at most floor((b−C)/2), a term on the right. As all f_C are nondecreasing, swapping each inversion preserves improvement. Moreover the descending ordering gives the best possible ceiling at every prefix among all orders: at a fixed length choose the largest available caps by monotonicity in C, then order those caps descending. For d=20 and cap bag {3,10}, the descending order leaves ceiling 7 versus 8 in the opposite order.

Exhaustive check over every four-cap list C_i∈{0,…,4} and d∈{0,…,20}: 13,125 schedule/input pairs. Enumerated every reachable set, checked both simultaneous minima and the reverse threshold, and checked the ordering inequality. The endpoint/cardinality argument is independent of this finite check.
