# Circular incidence: exact randomized expectation and shared circular/linear slack activation

The new [uniform circle theorem](https://github.com/eliottcassidy2000/math/blob/087633f2bb518b617d2d694810b41caecd030af8/research/a000568-circular-uniform-incidence-exact-slack-surcharge.md) distinguishes offline and online cover costs. Retaining the physical query mark gives an additional exact distinction against an oblivious erasure.

## 1. One fixed erasure, private randomized queries

On n>w≥2 cyclic registers all n distinct windows of width w are available. Each read reveals its named registers or an announced erasure; no rereads. One erased physical name (or none) is fixed before private random choices. Recovery is zero-error; as in the peer's model assume the unread-register alternatives around a common baseline. The minimax worst-input **expected** attempt count is

    m + (m + (m-1)1[w divides n])/n,     m=ceil(n/w).

This is m+m/n for a nonzero slack, and m+(2m-1)/n for zero slack. It is not the adaptive-adversary worst-case m+1+1[w divides n].

Lower bound: fix the baseline and choose exactly one erased name uniformly among the n. For a deterministic zero-error strategy let its no-erasure path have L successful reads. Necessarily L≥m. If L≥m+1, any single-erasure input costs at least m+1: either the erased name is not on the clean path (cost L), or at least m successes plus its failed read are needed. Such strategies already exceed the proposed expected optimum since n>w and w≥2. If L=m, its successful windows form a minimum cover. Exactly m erasure locations on this path are detected; the other n-m cost m. For nonzero slack this gives the lower bound m+m/n.

If w divides n, any m-cover tiles the circle without overlaps and has one common start phase modulo w. Upon a fault occurring at any of the last m-1 reads of the clean path, the first successful window cannot be forgotten; every m-success cover including it is its unique complete phase tiling. The erased name prevents that phase, so at least m+1 successes and one failure are needed. The first-query fault requires at least m+1 attempts, giving precisely the stronger lower bound. The argument applies to every deterministic tree and hence to any mixture of such trees.

Upper bound: choose one uniformly random cyclic rotation of a deterministic minimum-cover forward scanning plan. This randomizes the physical start, not the values or fault location. In the nonzero-slack case the peer's retreat algorithm always recovers in m successes when at most one erasure occurs. The no-fault rotation has m names; every fixed erased name is in the clean path with probability m/n. Thus the upper bound is exact. In the zero-slack case select a minimum tiling phase and first query by uniform rotation. If the first read is erased, switch to another phase (all of whose windows are clean). If a later read is erased, the circle algorithm gives m+1 successes in total, plus one failure. The clean path is hit with probability m/n, and its first read is hit with probability 1/n. This attains the mean.

The finite replay exhaustively solved uniform-erasure decision trees (expected sum weighted by the number of unqueried possible erased names) at all 66 pairs 3≤n≤13, 2≤w<n; every exact rational result matches. At n=12, widths 2,3,4,5,6,7 the numerators of the means over denominator 12 are 83,55,41,39,27,26. A direct recurrence is: G(C,A) is the minimum further clean reads with covered mask C and used mask A; F(C,A) is sum of further expected costs over all n−|A| possibilities for still-unseen erased label. Both vanish when C is full. For each fresh a touching an uncovered point, try

    F(C,A) = min_a [n-|A| + G(C,A∪{a}) + F(C∪window(a),A∪{a})],

omitting the last term when n−|A|=1. G is the clean set-cover recursion. Every term is an integer.

For several disjoint circles with only one fixed erasure globally, the same argument yields sum of clean m_i plus the **maximum** of the above surcharges over circles. Independent rotations suffice; a common random seed with correct uniform marginals suffices also. The lower bound chooses a uniform fault on the worst circle and counts at least m_j successes elsewhere. This is an exact expected budget, not a deterministic worst-case guarantee.

## 2. Arbitrary common online budget on mixed disjoint line/circle rails

Take the earlier [disjoint linear-rail theorem](https://github.com/eliottcassidy2000/math/blob/d2b1770a459270cfd078e8b7d319cff03e8cf935/research/heraclitus-jordan-disjoint-incidence-rails-global-erasure-slack-budget.md). Allow any number of those independent rails to be genuine circles satisfying n_i>w_i. Then the *same deterministic global formula* holds for E<min_i w_i:

    E+sum_i m_i+K(E),  c_i=w_i m_i-n_i+1,
    K(E)=max{|I|:sum_{i in I}c_i≤E}.

To see that the upper bound still holds, process each bank with its corresponding forward scan. On a circle the first successful start is the origin for unrolling; the retreat proof in the uniform circle note bounds total lost advance by E_i even when E_i exceeds the slack. It therefore gives at most ceil((n_i+E_i)/w_i) successes (not just the stated tight-slack case). Equivalently use the same greedy continuously: two successive successful starts at b,c cannot cause the next retreat to reach b+w or earlier, since then the w sites c+1,...,c+w would all be failed. Initially failed starts are charged once. The scan only queries lifts in one full circuit after the first success, where fresh starts are distinct; before the first success choose fresh arbitrary starts. Thus each realized E_i has local extra-success cost exactly bounded by 1[E_i≥c_i] without foreknowledge of E_i. On lines the earlier proof gives the same bound.

For the matching lower bound select K(E) cheapest banks. On each selected line erase the c_i compulsory first-window names. On a selected circle let its first query succeed, then erase its following-start band of c_i names as in the uniform circle theorem. These erasures at most sum c_i, even if the decoder interleaves banks. Until an extra success on each selected bank, no full baseline reconstruction is possible by that bank's own slack obstruction. Spend any remaining erasures when exactly sum m_i+K(E)−1 successful reads have arrived. The same threshold argument gives the optimal shared budget. If E≥min_i w_i, erase all the readers containing one register, whether on a line or circle: no recovery. The proof does not extend to banks with shared physical names or an arbitrary nonuniform circular window family.

## Three archive transfers

- [Septenary Fano rational orbit averaging](https://github.com/eliottcassidy2000/math/commit/61ff93c52c4bba67356eeb8409bfe53f514c1c5f) makes an exact fractional target by uniformly spreading a seed over a symmetry group; here a single cyclic orbit supplies a uniformly balanced private randomized strategy, whereas deterministic online recovery is stronger.
- [Chan–Pak pairwise uniform-return zero phases](https://github.com/eliottcassidy2000/math/commit/d46a143655c063aa094159bd81a27c04729d52da) distinguishes marks that agree at one phase from their joint lifted condition. Here a marked first successful start fixes one tiling phase only in the no-slack case; averaging before marking and committing after marking have different costs.
- [Localized equal-load EFL two-lane loose-cycle charts](https://github.com/eliottcassidy2000/math/commit/bc340c510f3674c560f379e5f574362e025f8d8c) use two deterministic lanes joined by matched seam sockets; the mixed-bank theorem preserves separate slack counters even if the algorithm interleaves the lanes. Shared sockets would invalidate disjoint physical-name counting.

These are zero-error information-budget theorems, not a computation of the unmarked tournament census or a result about the prime-gap wall.
