# Exact uniform-line multicover after arbitrary named deletions

The [Euler mixed-fault law](https://github.com/eliottcassidy2000/math/blob/651c04b83728bef1bfc5593ea9c71f06374fbc62/research/euler-jordan-shared-interval-mixed-fault-law.md) and [arbitrary-t extension](https://github.com/eliottcassidy2000/math/blob/763407bdc30fc52af3adebcd3188965add2d4e20/research/riemann-jordan-shared-interval-arbitrary-mixed-fault-law.md) express the sharp adaptive budget via a worst static multicover K_r(e), but leave that combinatorial parameter unevaluated. For uniform truncated windows we can now eliminate it for *every* requested multiplicity.

Let n≥1 ordered registers, width w≥1, and one physical query at each end a=1,...,n+w−1 with support [a−w+1,a]∩[1,n]. Let K_r(e) be the maximum minimum r-cover size after deleting at most e distinct physical queries. If r+e>w the cover can be impossible. Otherwise exactly

    K_r(e) = sum_{i=1}^r ceil((n+e+r−i)/w).

Thus the erasures act as a single global shift of the length, not a per-block width reduction. Equivalently K_r(e)=K_r(0) evaluated at n+e.

## Lower bound by deleting the top e first-window names

Delete {w−e+1,...,w}, empty if e=0. For any r-cover, sort its distinct selected ends x_1<...<x_k. Position 1 requires at least r ends ≤w, so x_i≤w−e−r+i (1≤i≤r). If x_j<n, position x_j+1 needs r readers whose ends exceed x_j and are ≤x_j+w. Hence j+r≤k and x_{j+r}≤x_j+w. The last r ends all exceed or equal n because the last register has r readers. Splitting the sorted list by index modulo r gives r chains, each first end bounded as above and successive gaps at most w up to its first end ≥n. Chain i must contain at least ceil((n+e+r−i)/w) reads. Summing proves the claimed lower bound. This uses physical distinct names, not interval multiplicity permitting rereads.

## Upper bound: chronological blocks with disjoint erasure charges

Extend the end coordinate to all positive integers, regarding names past n+w−1 as never erased; we will not use such names in the final cover. Fix any deletion set D of size≤e. For convenience start with the artificial sorted r endpoints x_(0,i)=i−r. In block b, let t_i=x_(b−1,i)+w, and let E_prev be the total number of erased names charged to earlier blocks. Form the interval

    I_b=[t_1−(e−E_prev), t_r].

Let d_b be the number of D-names in this interval. Choose x_(b,i) to be the (t_i−t_1+1)-th surviving name, counting from t_1−d_b. Such a name exists in [t_i−d_b,t_i]: there are at least t_i−t_1+1 survivors at or below t_i within [t_1−d_b,t_i], and the indicated rank cannot be reached before t_i−d_b. These names are strictly increasing. Update E_b=E_prev+d_b. The inequalities are

    x_(b−1,i)+w−d_b ≤ x_(b,i) ≤ x_(b−1,i)+w,
    bw−r+i−E_b ≤ x_(b,i) ≤ bw−r+i.

The charged intervals are disjoint and positive. For the first block its left end is w−r+1−e≥1. For the next block, compare its left end to the previous right end. If the previous block started with accumulated charge E_old and spent d, this difference is at least

    w−d−(e−E_old−d)−(r−1+E_old) = w−e−r+1 ≥1.

Here the width bound for the preceding endpoint vector follows from the displayed inequalities. Thus no erasure is charged twice, E_b≤e, and no chosen endpoint from one block duplicates a previous one. Each i-chain's consecutive endpoints differ positively and at most w, the first is ≤w, and its b-th endpoint is at least bw−r+i−e. Therefore chain i covers all n registers by its first ceil((n+e+r−i)/w) choices or earlier. Stop each individual chain at its first endpoint ≥n. Every retained physical name is ≤n+w−1: its predecessor was <n and its advance at most w, or it was a first endpoint at most w. Discarded later artificial choices are used only in the proof, never in the finite queried bank. The r chains are disjoint, so together they give the required r-cover. This establishes the worst static cost uniformly, without estimating an average deletion density.

If r+e>w, erase enough of the w readers at one register to leave fewer than r; no r-cover is possible.

## Consequence for arbitrary silent tuples

Apply the arbitrary-t theorem with r=t+1 and feasibility w≥2t+e+1. The optimal adaptive worst number of fresh attempts becomes the explicit integer

    e+t + sum_{i=0}^t ceil((n+e+i)/w).

The exact fixed-bank cost is sum_{i=0}^{2t+e} ceil((n+i)/w), since it must be a clean (2t+e+1)-cover. The formulas use the named-tuple model with singleton alternatives on one common baseline. For w=3,t=1,e=0,n=9 the adaptive cost is 8. At n=100,w=7,t=2,e=2 it is 49 versus 106 fixed. This is not a claim that every cyclic-module Jordan incidence generalizes to arbitrary w or that all the demanded independent coordinates are actual prime-gap observables.

For multiple independent uniform lines subject to one common online erasure count, the same static formula also yields a finite allocation computation: distribute no more than e erased names among the rails to maximize the sum of their K_r(e_i). The peer theorem applies to the disjoint union laid out with no cross-bank queries, and its final t-charge is global, not repeated at every rail. Exact dynamic programming over the integer erasure budget evaluates this maximum; additional per-rail feasibility is w_i≥2t+e+1.

## Finite replay

Compared the exact static farthest-right greedy multicover (the peer's exchange proof) against the formula over every deletion choice in 803 parameter cases: 2≤w≤7, 1≤r≤w, 0≤e≤min(3,w−r), 1≤n≤11. All 36,333 deleted-name sets respected the upper bound and the worst matched the formula. The proof above works also for larger w,e,r.

## Three new archive transfers

- [Restricted Gilbreath magnitude-palette overlap matching](https://github.com/eliottcassidy2000/math/commit/62099a428724c1b592f2a2ba983b4de0be27da48) sweeps breakpoints so each new overlap edge introduces a fresh interval and the support is a forest. Here disjoint charged blocks let each forbidden endpoint be paid once, rather than repeatedly at each depth.
- [Primitive wheel-1155 matching-layer seam check](https://github.com/eliottcassidy2000/math/commit/29b2e3ffa4a51c76a0cd9d6af007341c78a8f715) retains the actual time index at a shared boundary rather than just equal states. Here the ordered index modulo r identifies the lane and its next chronological endpoint; equal coverage alone cannot permit reusing a physical name.
- [Rank-five rotated tesseract dissection with 30 moves](https://github.com/eliottcassidy2000/math/commit/a1f21290069057f4b7b4c2ecab43119009e9f9d5) uses a triangular backwards candidate bound and separates physical labels from logical cells. Here the ordered rank construction gives explicit feasible intervals in each successive block and retains only physical endpoints inside the original finite horizon.

This closes the scalar multicover parameter for uniform lines and combines directly with the verified peer tuple-fault formula, not with general arbitrary circular intervals or an unrestricted number theoretic conjecture.
