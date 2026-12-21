# An ordinary Aut halting compiler with locally finite, always-countable seeds

This changes the input category, not the successor operation. In the original finite-table problem, the seed must be one explicitly given finite group and the compiler remains open. Here the seed is a countably infinite locally finite group with a uniformly computable multiplication table on domain N. The successor is **the whole ordinary automorphism group**, with no chosen subgroup, no marked update and no external choice after the seed. The two following claims hold in this relaxation:

1. For a machine halting at time t, both canonical and abstract finite stabilization first occur at rung t+1. If the machine never halts, all finite-stage groups are pairwise nonisomorphic.
2. There is also a uniform family indexed by c.e. sets W_e in which finite-stage stabilization holds exactly when W_e is finite, and the first rung is 1+|W_e| on those inputs. Thus stabilization is Σ⁰₂-complete within this family of indices, a strict strengthening of the halting reduction.

The later groups may be uncountable; here they already are at rung one. The claim is not a computable presentation of every successor. The seed need not be finitely generated. Compare [Riemann's always-countable carousel control](https://github.com/eliottcassidy2000/math/blob/bc387750b31c8f902f5577e61d829cadb700ac10/research/riemann-recaman-carousel-local-halting-automorphism-tower.md): that control can keep the seed finitely generated, but its nonhalting D∞ branch already repeats abstract type. The two relaxations keep different features.

## Tagged finite timers

Use the [archived binary-carry timer](https://github.com/eliottcassidy2000/math/blob/ecd785bd55bb01d24a20de1124803d1e7e5bef59/research/automorphism-tower-infinite-pairwise-different-by-tagged-carries.md), built from [Thomas's finite carry construction](https://sites.math.rutgers.edu/~sthomas/tower.pdf#page=22). For n≥0 choose k_n=n+7 and a timer B_n of full height n+1 with tag A_(k_n). Write B_n[j] for its j-th canonical rung. Each strict step doubles its order, the last rung is complete, and the socle is A_(k_n)^(2^(n+1)) with faithful conjugation at every rung. These finite groups and any prescribed rung can be computed from n, even by the brute-force finite-table operations if efficiency is irrelevant.

Given any uniformly computable integers 1≤h_n≤n+1, set
```
G(h) = direct_sum over n of B_n[n+1−h_n].
```
Only the choice of where each bank starts varies. Every seed has the same abstract socle, the direct sum of the tagged socles above. In particular, varying which banks will still grow does not encode the machine merely into which simple tags exist.

The domain of finite-support tuples with legal block values is decidable: a query uses only finitely many computable h_n. Multiplication and inversion are coordinatewise. Enumerate its canonical codes without duplicates in increasing code order; it is infinite, so taking an nth code and finding the index of a code give effective bijections to N. This yields a presentation on all of N, not a finite group hidden in a sparse domain. Every finitely generated subgroup is supported on finitely many finite blocks, so the seed is locally finite.

## One tagged argument works for both the sum and the product

For either restricted or unrestricted product of these bank rungs, every nontrivial normal subgroup contains a supported minimal normal of one bank: take a nontrivial coordinate of one element and commute with the supported socle there. The commutator is supported on that bank and is nontrivial because its socle is self-centralizing. A minimal nontrivial normal subgroup inside that intersection is also normal in the whole product, because the entire supported bank is present and other banks centralize it. Conversely each bank's supported minimal normals remain minimal in the whole product. Thus there are no additional minimal normals straddling banks.

Group the supported minimal normals by their simple composition factors. All tags A_(k_n) are distinct, so the n-th bank's socle is recovered intrinsically. Its centralizer is precisely the bank's complement; the double centralizer is the supported n-th bank because each coordinate is centerless. Automorphisms preserve each of these blocks. They act coordinatewise, as seen by comparing commutators with the supported bank (the difference centralizing it in its own coordinate must be trivial). Every family of coordinate automorphisms is allowed: on the direct sum it preserves finite support, and on the full product there is no support restriction. This proves both the abstract factorization of ordinary Aut and the formula for its canonical inner map.

Therefore rung zero is the direct sum, and at every finite rung j≥1 the whole group is
```
product over n of B_n[min(n+1,n+1−h_n+j)].
```
The inner map from rung zero to one is the coordinatewise embedding into the full product. Rung zero is countable and rung one uncountable, so they are not abstractly isomorphic. For subsequent rungs, an unfinished bank is an intrinsic finite block whose order strictly changes, hence forbids an isomorphism. If every bank is finished the next inner map is an isomorphism. It follows exactly that the first fixed rung is sup_n h_n when finite, and there is no finite repetition when this supremum is infinite.

## Computational inputs and what remains

For a machine M, take h_n=1+min(n,t) when it halts at time t, and h_n=n+1 when it never halts. Simulate just n steps to compute h_n, so this definition never needs an answer to halting. The formula above proves the announced exact times. For W_e, take h_n=1+min(n,|W_(e,n)|) with W_(e,n) the finite set enumerated by stage n. Its supremum is 1+|W_e| when finite and infinite otherwise. The classical FIN index set is Σ⁰₂-complete; alternatively within these seeds stabilization is stated directly as ∃B∀n h_n≤B. This is a complexity claim for this effective family, not an upper bound for arbitrary computable groups.

The structural transfer is the [binary Ferrers carry clock](https://github.com/eliottcassidy2000/math/blob/bc387750b31c8f902f5577e61d829cadb700ac10/research/marked-permutation-towers-exact-binary-after-first-step.md) with an array of characteristic banks. Like the [Recamán first-landing register](https://github.com/eliottcassidy2000/math/blob/7f3e9b741fd27643fc314184d2d99eff8f5409a7/05-knowledge/results/recaman_852655_landing_gates_20261201/README.md), each named finite read has a bounded simulation budget, but the overall stopping time is not decided by such a read. Unlike the marked subgroup selector, the resulting Aut transition is not told what the next instruction is; the reduction stores bounded prefixes at **infinitely many** independent intrinsic coordinates. Removing that infinite storage while retaining an ordinary Aut successor is exactly the missing finite-seed step. One useful next test is to internalize a repeatable single-bank return step that simultaneously increments a characteristic clock and preserves a machine-dependent state. A collection of finite endpoint timers cannot supply that step on its own.
