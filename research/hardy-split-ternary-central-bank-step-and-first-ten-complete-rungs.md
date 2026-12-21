# Split ternary towers: a center takes two steps to become an affine bank

In the ordinary split perfect-rotation family (p,e)=(3,1), seed at rung zero, the first complete rungs for T=1 through 10 are:

| T | 1 | 2 | 3 | 4 | 5 | 6 | 7 | 8 | 9 | 10 |
|---|---|---|---|---|---|---|---|---|---|---|
| First complete | 5 | 5 | 7 | 8 | 9 | 9 | 12 | 11 | 14 | 14 |

This is a correction to some of the lower-height entries and an extension to T=8,9,10. It agrees with [Cauchy's T=5 table](https://github.com/eliottcassidy2000/math/blob/899dc4e2d1256d85b6d105ed44b4782c2a50449e/research/cauchy-split-ternary-fifth-height-first-complete-rung-nine.md). It uses [Heraclitus's starting rung, exact F3 cocycle calculation, and tensor-flip test](https://github.com/eliottcassidy2000/math/blob/6d5c363cd1c109c8c30e11bf7706e6cab5133692/research/heraclitus-perfect-rotation-split-ternary-first-complete-rung-five.md) and Riemann's correction at T=4.

## Read the input center, not its output

For centerless H and abelian A, the building block is
`Aut(H × A) = Hom(H_ab,A) ⋊ (Aut(H) × Aut(A))`.
The output of a one-dimensional binary center is an elementary abelian group of dimension b=dim Hom(H_ab,C2), **not** an affine bank: GL1(2)=1. Only the next Aut acts on those b new coordinates. In the cases below H's odd-primary abelianization is trivial, and Aut(H) acts trivially on its binary abelianization. The latter holds for the complete factors, the perfect factors, and the unswapped pair of perfect factors. For A=E_d × C_(3^a), E_d=C2^d, the cyclic odd companion independently goes to C2 × C_(3^(a−1)) if a>0 and vanishes when a=0. The binary output is E_b when d=1; when d>1 it is B(d,b)=(F2^d ⊗ F2^b) ⋊ GL_d(2). Before a displayed step, b is 3 from the fixed J plus the binary characters of the other **input** factors. A swap and the creation of a new binary bank can therefore occur on the same transition without the new swap character entering that bank.

Write F_d=Aut B(d,3), W=F_4²⋊C2, P=Aut B(5,4), V=P²⋊C2. Write D=C3 and use multiplicative notation for direct products. All entries omit J. For T≥3 the starting companion at rung 3 is E4 × C_(3^(T−2)). The earlier rungs have nontrivial center by the source formula. The cases T=1,2 use the cited starting proof.

| T | Consecutive rungs, ending at first complete |
|---|---|
| 3 | rung 4: B(4,3) E1; F4 E3; F4 B(3,3); F4 F3 |
| 4 | rung 5: F4 E4; F4 B(4,3); F4²; W |
| 5 | rung 6: F4 B(4,3) E1; F4² E3; W B(3,3); W F3 |
| 6 | rung 7: F4² E4; W B(4,3); W F4 |
| 7 | rung 8: W B(4,3) E1; W F4 E4; W F4 B(4,4); W F4 M; W F4 M⁺ |
| 8 | rung 8: W B(4,3) E1 D; W F4 E5; W F4 B(5,4); W F4 P |
| 9 | rung 9: W F4 E5 D; W F4 B(5,4) E1; W F4 P E4; W F4 P B(4,4); W F4 P M; W F4 P M⁺ |
| 10 | rung 9: W F4 E5 C9; W F4 B(5,4) E1 D; W F4 P E5; W F4 P B(5,4); W F4 P²; W F4 V |

Here M has translation F2^4⊗F2^4 and quotient GL4(2)²; M⁺ adds interchange of the tensor axes. At T=7 the two-stage center B(4,4) followed by two-stage tensor completion costs one more round than T=8, where the 5×4 rectangle excludes the flip. At T=10, the sole last delay is a genuine exchange of two newly equal P factors, not a tensor flip inside either P.

## The new 5×4 block and separation

For n≥4 one has H¹(GL_n(2),F2^n)=0 directly. For a cocycle c, t_ij=I+E_ij forces the j-coordinate of c(t_ij) to vanish by involutivity. Commuting t_ij with t_kl, for l outside {i,j} and k outside {i,j,l}, forces its l-coordinate to vanish: the equality compares an e_k multiple with an e_i multiple. Hence c(t_ij)=a_ij e_i. The elementary commutator [t_ij,t_jk]=t_ik gives a_ik=a_jk for distinct indices (compute the first-coordinate translation in the affine commutator). The a_ij thus depend only on column j, exactly a coboundary. The transvections generate. Restriction to a single axis and vanishing invariants then also give H¹ for the tensor of the two natural modules in the product quotient.

Consequently P is (F2^5⊗F2^4)⋊(GL5(2)×GL4(2)). The first normalizer adds the full second linear axis and no flip because the input quotient has only the first axis. In P, the two simple quotient factors are nonisomorphic; the graph automorphisms of either factor send its natural module to its inequivalent dual, so no such quotient automorphism survives the module test. The common commutant is scalar and F2 has trivial scalar units. The cocycle vanishing and faithful module imply P is complete. This is the same compatible-pair argument as for F4, but does not assume the two axes have equal dimensions. The perfect residual of each wreath W,V is its characteristic base; its centralizer is trivial and all automorphisms of the base already occur by conjugation. Thus both are complete and directly indecomposable. The one-axis blocks are directly indecomposable by the simple-quotient argument, and the two-axis unflipped blocks and M⁺ are directly indecomposable by irreducibility and faithful action of the quotient on the largest normal 2-subgroup. For M⁺ irreducibility already holds on its product subgroup.

For the centerless direct products, distinguish J by its nonabelian socle type PSL3(4), absent from the other composition factors. Distinguish the other indecomposable factors by quotient simple types with multiplicities, orders and, where applicable, perfectness: GL3(2), GL4(2), GL5(2) are pairwise nonisomorphic; in particular P and B(5,4) have different simple-factor lists. W has two GL3 and two GL4 composition factors, V two GL4 and two GL5, M⁺ two GL4. Accordingly the only direct exchanges in the table are displayed equal pairs. A nontrivial center, an incomplete bank, an uninstalled tensor flip, or an unswapped equal pair excludes every earlier candidate.

This is an exact ordinary-Aut table, not a general timer law or an undecidability construction.
