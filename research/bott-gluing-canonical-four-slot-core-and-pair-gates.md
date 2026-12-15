# A canonical four-slot obstruction after Bott phase cancellation

The [binary-shadow classification](https://github.com/eliottcassidy2000/math/blob/3d4b00da4e350f9bf495d792ea3fa64be08eba39/research/bott-eight-free-gluing-and-binary-shadow-classification.md) determines when the diagonal mod-four form can have a free metabolizer. Here is an explicit **local gate** and a reduction of every aggregate-cancelled diagonal to neutral pairs, free eight-blocks, and at most one exceptional four-block. It gives a concrete small role for the [four-vertex, eight-tiling chart](https://github.com/eliottcassidy2000/math/blob/3fe2d99b5eacf64aae9cfa7ba5832e7bdce1a3a6/05-knowledge/results/four_vertex_cubic_returns_and_even_tetrahedron_20261209.md) without turning the quadratic gate into an arc flip.

## Exact pair gates

Write p_i=d_i+4y_i mod 8, where d_i in {1,−1} is the sign determined by p_i mod 4 and y_i is a bit. The diagonal pairing on (Z/4)^n is determined by D=diag(d_i). For a binary vector v of even Hamming weight define

    T_v(x) = x + 2 v (v^T D x) mod 4.

This is an involutive pairing isometry: it is I plus twice a rank-one map, and the symmetric cross increments in the pairing sum to a multiple of four. For Q_y(x)=sum_i p_i x_i²/8 mod 1, expand the squares. With a=v^T D x, the base-form difference is (a²/2)(1+v^T D v), which equals a/2 mod 1 since v has even weight. The already present 4y_i term is unchanged because x mod 2 stays fixed. Hence

    Q_y(T_v x) = Q_(y XOR v)(x).

Thus any even set of high bits can be toggled by an explicit isometry; for a two-register gate it toggles just those two. If only such pair gates are available, the exact minimum to change y to y' of the same parity is half their Hamming distance, by pairing the disagreement set. Opposite parities cannot be joined by such gates. A whole even-support gate does the same operation in one step, but uses all its named registers.

## Reduce every cancelled packet

Let sigma=sum_i d_i. When the aggregate Gauss phase cancels, sigma+4|y|=0 mod 8. If sigma=0 mod 8, |y| is even and the gate removes all high bits. Split into opposite-sign pairs (with a free diagonal isotropic line), and same-sign blocks of eight (with the explicit [free eight-block](https://github.com/eliottcassidy2000/math/blob/cea8ea01dcc19773ec59c96f45488413c27d923e/research/fermat-offset-bott-eight-gauss-phase-and-marked-prime-obstruction.md)). If sigma=4 mod 8, |y| is odd; concentrate the high bit on an arbitrary site of the majority sign. Pair off opposite signs and strip eight-blocks, keeping the high bit among the last four. The unique kind of remaining obstruction is (1,1,1,5) or its negative. Its diagonal subgroup construction supplies a rank-one free factor and two Z/2 factors.

To see that the two order-two factors cannot disappear, a putative free full-rank metabolizer reduces mod 2 to a binary self-dual code. Its reduced words necessarily obey sum_i d_i c_i=0 mod 4 (reduce the quadratic equation before dividing by eight). The normalized Gauss sum of c↦i^(sum_i d_i c_i) is exp(pi i sigma/4), and a self-dual isotropic binary subspace would force it to be 1 by coset cancellation. This contradicts sigma=4 mod 8. Thus the maximum rank is n/2−1 in this case. The reduction gives the actual shape, not only a comparison of Gauss phases.

## The five-tiling coordinate and the smallest stabilization

For the size-four census 1,1,1,5, the four label slots have d_i=+1, and the unique size-five fiber is the marked one at y_i=1. Treating the **label position** as variable, moving the high bit from any slot to another costs exactly one pair gate. Those four positions form a K4 of possible arithmetic relabelings, while their total phase, signed mod-four signature, and rank defect all agree. This calculation explains exactly which designation is lost; it is not a statement that an actual tournament arc flip permutes the metagraph weights.

Appending any free, phase-cancelled block cannot fix this defect, since its sigma is zero mod 8. A cancelled stabilizer must itself have sigma=4 mod 8 to remove the obstruction, requiring at least four more labels. Four suffice: append the same quartet, move its two high bits away by one pair gate, and apply the free eight-block. Thus the elementary two-torsion defect is stable under free additions but cancels with a second copy, with an explicit smallest stabilization.
