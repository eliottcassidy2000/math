# Chan–Pak and the pentagon: coherence, a sharp obstruction, and an exact selector test

This continues the [polygonal substitution lifts](../constructible_polygonal_tournament_lifts_20261208/README.md), [signed apex moves](../marked_move_cut_calculus_20261208/README.md), and [three-readout tournament cells](../digit_cubes_tournament_moment_register_20261208/README.md). The question is whether a natural bijection proves the [Chan–Pak spectrum conjecture](https://www.math.ucla.edu/~pak/papers/DominoPermanent16.pdf). There is an exact bijection, but it has to act on the right objects. A new factorial constraint rules out a tempting class of universal repairs.

## 1. The pentagon that really commutes

Fix a hierarchical substitution, with uniformly oriented comparisons across sibling modules. Take an ordered Hamilton path or a tuple of ordered named paths. At a given level compress every maximal run in one child module to one visit, retaining the ordered list of runs. Decompress by substituting the lists back into the visits. These are inverse **set maps**. If a module is later refined, further mark the changes of child label within each retained run; restoring the flat vertex word is independent of the parenthesization of four successive flattenings of these same nested data. Both paths around the [Mac Lane pentagon](https://math.mit.edu/~etingof/tenscat.pdf) send every record to the same flat labelled word, with the same path boundaries. This is a coherence statement for fixed substitutions and fixed ports, not a license to reorder block factors or introduce a different quotient. Even the order-15 examples in the previous note can produce different H when the top-level organization changes.

The direct-sum/product interpretation of the bijection matters: sum over possible visit words, and take a product over the covers of the named modules. The pentagon allows verified local translations to be composed without an ambiguity of brackets. It cannot supply a missing elementary translation just by identifying bracketings.

## 2. The excursion factorial: a physical limitation of unmarked associativity

Let C[-] be any single-hole tournament substitution context, treating the hole as a module (each exterior vertex sees every interior vertex the same way). Let c_r(T) count ordered covers of T by r nonempty paths. Encoding each global Hamilton path by its r visits to T gives
\[
H(C[T])=\sum_{r\ge1} a_r(C)c_r(T).
\]
Here a_r counts schedules with a generic hole visited r times and every exterior vertex used once. Between successive visits there lie r−1 nonempty, disjoint exterior excursions. **Permuting these excursions is a free S_(r−1) action on schedules**: the endpoints of each excursion still meet the same uniform module, and no adjacency joins two adjacent excursions without going back through the module. Prefix and suffix outside the module are left fixed. Therefore
\[
(r-1)!\mid a_r(C).
\]

This is sharp at every r, via a context on 2(r−1) exterior vertices. Split them into B_i and D_i, i=1,...,r−1, with hole→B_i and D_i→hole. Orient B_i→D_j iff i<=j. Each excursion needs at least two exterior vertices. At r visits all excursions have exactly two, and the prefix and suffix are empty. The admissible perfect matching is unique (the triangular board forces B_i to D_i), while the r−1 excursions may occur in any order. Thus \(a_r=(r-1)!\), and no higher visits are possible. The context constitutes a triangular **test for hidden run counts**: if two modules agree below c_r, this sharp reader changes H by exactly (r−1)! times the difference at c_r. A scalar H is not a sufficient compositional datum. Conversely equality of all run counts makes modules indistinguishable under every such single-hole H context, by the expansion.

**The +2 barrier.** If T and T' have the same H and at least two vertices each, then
\[
H(C[T])\equiv H(C[T'])\pmod4
\]
in every unmarked one-hole context. For r=2, \(c_2=P_2-2H\); \(P_2\) is divisible by four for any tournament on at least two vertices, by the [odd-cycle packing expansion](https://arxiv.org/abs/2307.05569): a singleton contributes 2, and each nonsingleton cycle contributes 4. Thus the r=2 difference is divisible by four. For r>=3, \(a_r\) is even and \(c_r\) is even. The latter follows by inclusion–exclusion from \(P_q\equiv q^{|T|}\pmod2\); the number of odd q among the subsets of r named slots is 2^(r−1). The r=1 terms cancel. The same obstruction holds under many simultaneous H-matched replacements by telescoping one hole at a time.

More generally, for r>=2, if the two cores have the same order parity and agree on the first r−1 run counts, every H difference is divisible by \(4(r-1)!\) (orders at least two). For odd q, \(P_q\equiv q^{|T|}H(T)\pmod4\), since an odd-cycle packing leaves a number of components of the same parity as |T|. For even q each term has a factor of four. This gives Δc_j≡0 mod 4 for all j, and the excursion action supplies the factorial.

The obstruction really depends on uniform contacts. The replay exhibits a four-vertex H=5 core (upper-edge bit mask 4) with a new vertex beating exactly {1}, giving H=9. Reverse just its comparison with old vertex 2, so it now beats {1,2}: H=11. Same core, same size, one physical named comparison creates the forbidden-in-the-unmarked-model +2. The next search should preserve run positions or named contact classes rather than just collect more indistinguishable modules.

## 3. A working bijection for a genuine infinite parameter family

In the cyclic context \(C_3[T,\bullet,\bullet]\), there are three visit words in which T is visited once (the three cyclic orders), and exactly one with two visits (T,B,D,T). Consequently there is a canonical bijection
\[
\operatorname{Ham}(C_3[T,\bullet,\bullet])
 \cong ( \{0,1,2\}\times\operatorname{Ham}(T))\ \sqcup\
 \operatorname{Cov}_{2,\mathrm{nonempty}}(T).
\]
Thus \(H'=3H+c_2=H+P_2\), the old two-slot reader now interpreted as a disjoint union of actual path sets. Taking \(T=C_3\oplus TT_m\) gives \(H=3\) and \(P_2=12\,2^m\), because in an ordered join each named path is the concatenation of its two pieces. The outer counts are therefore
\[
3+12\,2^m=3(1+2^{m+2}),\qquad m\ge0.
\]
In particular this bijection produces the **absolute** counts 15 and 51, the constructible triangular and pentagonal examples from the previous session. It also produces every 3 times a Fermat prime other than 3. In fact a member of this sequence is an odd constructible side count iff \(1+2^{m+2}\) is a Fermat prime: a product of distinct Fermat primes has one binary 1 for every subset of the factor indices, with no carries; a two-bit number forces just one factor. This family does not depend on assuming there are, or are not, more Fermat primes. The family of tournaments is infinite; the constructible subfamily is not asserted infinite.

For an arbitrary T the same padding yields \(H(T)+2^mP_2(T)\). This is a reusable exact selector on a specified ray, not control of the coarse baseline for an arbitrary target. It is one answer to “which bijection proves something here?”: the visit-word bijection proves actual path-set cardinalities, not just equivalence of bracketings.

## 4. What a full selector needs

The symmetry present in the polygonal examples cannot itself solve the prime lane. **Every tournament with prime H=p>=5 is rigid.** Any automorphism fixes an ordered Hamilton path only if it is the identity, so the automorphism group order divides H. If it were nontrivial it would contain an element of order p, hence an orbit of p vertices carrying a cyclic tournament. On that orbit, each winning nonzero difference gives p distinct Hamiltonian paths by constant stride, at least p(p−1)/2>p. Adding a vertex never decreases H (each old path admits an insertion), a contradiction. Similarly if H=7p with prime p>=17, the p symmetry is impossible since p(p−1)/2>7p; possible automorphism orders are then only 1 and 7. Ordered strong-component factorization also says that prime counts, and 7p when 7 is forbidden, must be borne by one strong component, apart from transitive padding. An arithmetic selector for those lanes must normally build asymmetric port data, even when its recursion is formally coherent.

A precise sufficient induction target is the **odd binary tree**. For each odd N>1 exactly one of (N−1)/2,(N+1)/2 is odd; that is its unique smaller parent. Thus valid children of a state at m are \(2m-1,2m+1\). The only missing-parent repairs caused by deleting 7 and 21 are 13,15,41,43, all independently witnessed in the replay, along with the root 1. A closed family of **ready** marked witnesses with these five seeds and a physical child bijection
\[
\operatorname{Ham}(T_\pm)\ \simeq\ (\operatorname{Ham}(T)\times\{0,1\})\ \sqcup\{\star\}
\]
for the plus case, and the same doubled set with one distinguished element removed for the minus case, would give coverage by induction, omitting the two forbidden children and the trivial loop at 1. The bijections must apply to every ready state and leave the next tournaments ready. They need not be graph isomorphisms or arise from strict substitution. A pentagon identity can certify consistency of equivalent implementations of the local move once they exist; it does not prove those local moves, or the two forbidden counts, on its own.

So the proof obligation is explicit: produce reusable **nonuniform** contacts that preserve the continuation while moving absolute count by one relative to doubling. The ordinary run pentagon already works exactly, and the factorial theorem explains why trying to manufacture the needed shift solely through uniform associativity cannot close the proof. Chan–Pak remains open here.

Replay: node verify.cjs. The script checks sharp schedule coefficients (r<=5), five literal base masks, the named +2 switch, and the exact 3+12·2^m ray.
