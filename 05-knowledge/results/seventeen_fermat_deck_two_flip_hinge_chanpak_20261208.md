# Seventeen as a marked tournament deck, and a two-flip hinge at every later Fermat rung

## The deck is a bijection of actual paths

Write \(W_m\) for the tournament on \(0<1<\dots<m+1\) with every arc forward except \(m+1\to0\). The increasing path is exceptional. Every other path has form \(S^\uparrow,m+1,0,([m]\setminus S)^\uparrow\) for a unique subset of the \(m\) interior vertices. In particular \(H(W_m)=2^m+1\).

In \(W_4\) mark an interior vertex \(\star\) and retain the other three in spine order. Use the four boards of the [four-vertex reciprocity square](chanpak_reciprocity_pentagon_gate_20261205/README.md): start transitive and independently reverse 02 and 13. The path sets, in order, are
\[
(0123),\ (0123,1203,2013),\ (0123,0231,0312),\
(0123,0312,1203,2031,3120).
\]
They are four different boards, and paths in different boards remain different deck elements even if they spell the same order. Map the paths of \(W_4\) to the deck as follows.

| Wrap address | Path card |
|---|---|
| \(\varnothing\) | The unique path of the transitive four-board |
| A pair containing \(\star\) | A cyclic starting vertex in the triangle-plus-sink four-board, labeled by the other element |
| A pair avoiding \(\star\) | A cyclic starting vertex in the source-plus-triangle four-board, labeled by the one nonstar element missing |
| Full set | The spine path of the strong four-board |
| A triple | The nonspine path of the strong four-board whose start labels the missing element |
| \(\{\star\}\) | The path of the transitive three-board |
| Other singleton | A starting vertex in the three-cycle |
| Exceptional increasing path | The unique path of the two-board |

Label the three starts in each triangle in cyclic order by the three nonstar labels in spine order; label the strong board's four starts in spine order by all four interior labels. All four nonspine paths of the strong board have distinct starts, so the triples really are decoded without an arbitrary tie. Complementing a two-subset swaps the source and sink cards with the same marked triangle coordinate. This gives \((1,3,3,5)+(1,3)+1\) as an exact decorated-path bijection, not an induced embedding or a vertex symmetry. The marked triple is needed for this version of the reading.

The same addresses also explain the [archival 4,9,4 resonance](../../07-reflections/why-seventeen.md): rank one and rank three are four each; the remaining nine consist of rank zero, two, and four, plus the exceptional path. The six pairs group into the three complementary pairs of edges (the three perfect matchings of \(K_4\)); there are three leftover singleton states. This is a concrete alternative partition of the same address set, not an assertion about completeness of the older Vitali classification. Above this rung, fix four bit positions and an exterior address, and use the same deck on each four-bit slice. These slices share the other, exceptional, path if pointed together. The resulting deck identity \(2^m+1=1+16\cdot2^{m-4}\) does not test primality.

## The exact single-edit gap, and the two-flip repair

For \(m=2a\ge4\), the closest strictly smaller Hamilton total of any one-arc neighbor of \(W_m\) is
\[
H(W_m)-2^{a-1}.
\]
This is also the closest strictly smaller total among a single add, delete, or flip. Nevertheless a fixed **two-flip** operation lands exactly at \(H(W_m)-2\) for every \(a\ge2\).

Proof for one flip. An interior arc flip cannot lower the count. Inject the old paths using the flipped forward arc \(i\to j\) by swapping those two successive vertices. Their predecessor, if any, is below \(i\) and their successor, if any, is above \(j\); the only other backward arc is the wrap, which cannot meet \(i\) or \(j\). Unaffected paths stay unchanged; images using the reversed arc cannot collide with them. For endpoint flips use 0 as the apex (order reversal and converse exchange the endpoints), and a transitive spine of length \(m+1\). The contact word is \(O^m I\), with \(O\) meaning the apex wins. An inversion \(O_i I_j\), \(i<j\), contributes weight \(2^{\max(1,j-i-1)}\) in the standard [one-apex formula](polygon_mersenne_apex_gewirtz_20261201/README.md), which follows by choosing an even subset between the endpoints of an apex-containing odd cycle. For a flip \(O_j\mapsto I_j\), \(2\le j\le m\), the change is \(2^{j-1}-2^{\max(1,m-j)}\). At \(j=1\) the first term is absent. For \(m=2a\ge4\) the smallest-magnitude negative change is at \(j=a\), equal to \(-2^{a-1}\). Removing the exceptional arc gives 1. Deleting an interior vertex leaves \(W_{m-1}\), deleting an endpoint leaves a transitive board, and adding a vertex cannot reduce the count (insert it into each old path at a deterministic legal slot, then recover the old path by deletion).

For the two-flip repair, change contacts \(a,a+1\) in the \(O^m I\) word. Separately they change \(H\) by \(-2^{a-1}\) and \(+2^{a-1}\). Together the later flip cannot use the earlier flipped site as an \(O\), so the mixed term is \(-2\) from the adjacent pair. The four corner heights are exactly
\[
2^m+1,\quad 2^m+1-2^{a-1},\quad 2^m+1+2^{a-1},\quad 2^m-1.
\]
For example at 17 the square reads \(17,15,19,15\). At 257 it reads \(257,249,265,255\), with 265 the old \(s(200)\) control; the nearest single-flip loss is eight. At \(F_5\) it reads \(4{,}294{,}967{,}297\), \(4{,}294{,}934{,}529\), \(4{,}295{,}000{,}065\), \(4{,}294{,}967{,}295\). In particular \(F_2=17\) is the last Fermat rung where the canonical wrap has a one-flip predecessor at \(F_r-2\). Every later rung has distance exactly two from some witness of \(F_r-2\) using the three permitted operations. This is at the canonical endpoint, not a no-go at every witness of the same height. The two chosen moves need not stay inside the interval from \(F_r-2\) to \(F_r\).

## The common coin: motion on addresses versus lifting to a physical tournament

The exact arithmetic identity is \(F_r-2=\prod_{i<r}F_i\). Ordered joins multiply path counts, so the left side has a physically factorized realization. The two-flip hinge produces a *different* realization of that left side, one joined to the canonical \(F_r\) wrap by an exact local repair. No property of Fermat primality enters either construction.

The [F5 factor ledger](fermat5_tournament_factor_and_affine_break_20261208.md) already proves that both 641 and 6,700,417 have physical path witnesses, and hence the composite \(F_5\) has a separate factorized witness as well as the strong wrap. The old [projective-path clock](fermat257_path_mirror_field_tower_20261208.md) equips the wrap paths with cyclic addresses: \(\mathbb P^1(\mathbb F_q)\), \(q=2^{2^r}\), carries a regular cyclic action of \(\mathbb F_{q^2}^\times/\mathbb F_q^\times\) of order \(F_r\). This action is primitive exactly when \(F_r\) is prime (blocks of a regular group are the cosets of subgroups). That is an exact tournament-*address* reformulation of a further Fermat prime, not a reduction to Chan–Pak. At \(F_5\) the subgroup blocks really exist, but cannot be read as induced subtournaments of the wrap: every induced board has count 1 or \(2^j+1\), and neither 641 nor 6,700,417 has that form. The full cyclic action is not a vertex automorphism. Thus prime, factorable, and physically realizable are genuinely different axes.

There is a second exact obstruction explaining why the plus rail alone cannot resolve [Chan–Pak](https://www.math.ucla.edu/~pak/papers/DominoPermanent16.pdf#page=17). For odd \(N>1\), some \(2^m+1\) is divisible by \(N\) iff the valuations \(v_2(\operatorname{ord}_{p}2)\) are all equal and positive for primes \(p\mid N\). Prime-power lifting does not change those valuations; \(2^m=-1\) on each prime-power rail forces \(v_2(m)\) to be one less than the common value, and choosing the odd part of \(m\) a common multiple of the odd parts of those orders proves sufficiency. Requiring a Fermat rung adds the condition that all the orders modulo the prime powers be powers of two. Every \(7p\) is absent even as a divisor of any plus count of this form, because \(\operatorname{ord}_{7}2=3\). Yet 23 and 89 also have odd order of two and are realized as exact heights. For contrast, the 63–65 fork does pass the plus criterion: \(65=5\cdot13=2^6+1\), the two orders 4 and 12 sharing the same 2-depth. And 85, the product of two distinct Fermat primes 5 and 17, never divides a plus rung, because their depths differ. This is the precise distinction: Fermat asks whether a canonical address set **splits**, Chan–Pak asks whether an allowed number **lifts to actual paths**. Even admitting every ordinary integer as an address would not solve the lift.
