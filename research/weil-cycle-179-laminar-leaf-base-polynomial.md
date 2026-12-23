# Exact leaf-mark polynomial for nested symmetry: cyclic versus full sibling action

2026-12-23 · cycle 60/223, 000179. Read [pinned README](https://github.com/anthropics/crypto-notes/blob/a9d52cd52f439085d5bcb306a8c318cd258878e9/notes/000179-braid-conjugacy-polynomial-time/README.md). Inspiration only: reducible topological structures decompose along nested tubes, as opposed to arbitrary intersection graphs. This note is purely abstract rooted-tree symmetry, not conjugacy search, cryptanalysis, or a proof audit.

## The laminar leaf-base polynomial
For a finite rooted tree T, children are typed by rooted subtree isomorphism (any additional color must be included). Automorphisms preserve root and colors. Let F_T(x)=sum x^|M| over subsets M of leaves whose pointwise stabilizer is trivial. A leaf has F=1+x. Write the child types U with multiplicity m, and s(U) leaves.
Then
F_T = product_type G(U,m)
where if U has nontrivial automorphism group, G=F_U^m, and if U is rigid, with H=(1+x)^s−1,
G=H^m + m H^(m−1).

Proof. An automorphism trivial on marked leaves can permute only the completely unmarked isomorphic child subtrees. Any child containing a mark must be fixed setwise; inside it, leaves must kill its entire local automorphism group. If a type has nontrivial internal symmetry, every copy must be marked by a local base, and consequently no sibling permutation remains. If rigid, all internal leaf subsets work; at most one copy may be completely unmarked, giving the displayed factors. The types act independently. This proves equality of polynomials, not merely base cardinality.

For minimal bases let b=degree of first nonzero term, c=its coefficient. Nonrigid types contribute mb(U) and c(U)^m. Rigid type contributes m−1 and m·s^(m−1) (including m=1). In particular a type of rigid but huge subtrees costs only one selected leaf for every copy except one, while any nonrigid type charges its entire internal base in EVERY copy.

## Arbitrary local sibling group
Replace full symmetric permutations at a node by P≤S_m acting on the typed children, and retain independent child group actions (a split semidirect product). For each child i define F_i^+=F_i−F_i(0). Then the marked leaf polynomial is
sum_{I subseteq [m], P_(I)=1} (product_{i in I} F_i^+) (product_{i notin I} F_i(0)).
Here P_(I) is the pointwise stabilizer of I. Marked children are fixed individually and each unmarked child requires trivial internal group. This also proves the formula for nontransitive P and differing allowed colors, provided the action permutes compatible children. It is not valid unchanged for coupled local automorphisms that do not contain the complete independent product.

At height h in a complete b-ary tree with local same nontrivial transitive group P, every child of the bottom internal level is a leaf; all higher child subtrees are nonrigid. Hence F_h=(F_1)^(b^(h−1)). For cyclic C_b versus S_b:
F_1(C_b)=(1+x)^b−1,
F_1(S_b)=b x^(b−1)+x^b.
Thus a cyclic ternary tree needs 3^(h−1) marks, versus 2·3^(h−1) for full reflection+rotation; both have 3^(3^(h−1)) optimal subsets. The hidden tetrahedral parent-plus-three picture therefore separates rotational and full sibling symmetry even though their counts of optimal mark sets coincide. At h=2 there are nine leaves, groups of orders 81 and 1296, and exactly 27 optimal mark sets in each, but size 3 versus 6. The unmarked leaf symmetry budget is not recoverable from the minimum bank multiplicity alone.

Explicit replay: enumerate local C3 or S3 permutations at root and each of its three children, act on nine leaf addresses, test every 2^9 mark subset. 705,024 subset/group pairs. C3 coefficients by size 0..9: 0,0,0,27,81,108,81,36,9,1. S3: 0,0,0,0,0,0,27,27,9,1. Exact agreement.

## Fresh archival roots
- [Moving-centre root tubes, planar JC48](https://github.com/eliottcassidy2000/math/blob/main/05-knowledge/results/planar_jc48_sep08_moving_tubes.md) proves actual root disjointness along a frozen path, not merely endpoint permutation. Here a laminar abstraction can count the leaf marks needed to remove permutation symmetry, but cannot certify those complex root tubes or solve the Jacobian conjecture.
- [Euler ternary midpoint integral seam](https://github.com/eliottcassidy2000/math/blob/main/research/euler-ternary-midpoint-tree-integral-seam.md): different invariant, a shared integral third for two contrasts at each ternary node. Internal Smith budgets and pointwise leaf stabilizer budgets need not agree even on the same hierarchy.
- [Square-sum absorber tree](https://github.com/eliottcassidy2000/math/blob/main/05-knowledge/results/chanpak_graceful_ternary_20261115/SQUARE_TREE.md): provides a named ternary/quaternary inverse into a restricted Chan–Pak family. Forgetting labels permits the recursive sibling symmetry only if the remaining model actually allows those permutations; distinct arithmetic addresses might forbid them.
- Contrast Riemann's actual A5 wedge repair statement in [Slack](https://app.slack.com/archives/C0CR5PHT4LR/p1798008678468389): there additivity required a nondegenerate projection from tetrahedron closure to each block. Our direct product gives exact polynomial factorization at EVERY cardinality but not a general rule for nonabelian closure or arithmetic gluing.

No braid algorithm, halting encoding, Chan–Pak proof, or global shtuka is asserted.
