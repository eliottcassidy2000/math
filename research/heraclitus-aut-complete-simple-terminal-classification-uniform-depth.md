# The ternary cover cannot occur at a complete nonabelian simple terminal

The [marked-center criterion](https://github.com/eliottcassidy2000/math/blob/b50cd141c7278be1977c1216090895d35055de3f/research/heraclitus-aut-all-complete-simple-terminal-basins-marked-central-product.md) and [Shannon's saturation theorem](https://github.com/eliottcassidy2000/math/blob/42143ed04d51634de74464568f90e45fbafa7d2b/research/shannon-complete-simple-terminal-noncyclic-multiplier-mark-saturation.md) leave a possible long delay from a ternary central mark. The finite-simple classification eliminates that possibility here. Among complete nonabelian finite simple groups, the only ones with nontrivial Schur multiplier are

    Sp_6(2), Co_1, Ru, B,

and each has multiplier C₂. Thus *every* directly indecomposable finite seed that hits a complete nonabelian simple group does so within two ordinary Aut steps. The bound is attained at each of the four groups. This is for a complete simple terminal, not an almost simple terminal, a general complete group, or an arbitrary fixed point up to isomorphism.

## Classification check

Alternating simple groups all admit the odd-permutation outer automorphism. For finite simple groups of Lie type in the usual simply-connected construction, the ordinary (nonexceptional) multiplier is the rational center and its order is the order of the diagonal outer group. Hence completeness forces that part to vanish. This is the standard multiplier/outer-automorphism description, as in [Johansson, §2.3, Theorems 2.51–2.53 and Table 2.3](https://d-nb.info/1275918638/34#page=36), using the Gorenstein–Lyons–Solomon and Malle–Testerman classifications; see also [Steinberg](https://www.cambridge.org/core/journals/canadian-journal-of-mathematics/article/automorphisms-of-finite-linear-groups/16023F257E0F21D57873B1450E9F15E4) for the graph, field and diagonal automorphisms. The Tits group, the small derived-group exception not subsumed by another family, has an outer involution from the index-two parent.

For transparency the full exceptional multiplier table reduces as follows:
* Every listed PSL is not complete: in dimension ≥3 inverse transpose is outer; in dimension 2 either the odd-field diagonal or even-field field automorphism suffices.
* PSU₄(2) has an outer involution ([ATLAS](https://brauer.maths.qmul.ac.uk/Atlas/v3/group/U42)); PSU₄(3) has diagonal outer automorphisms; PSU₆(2) and ²E₆(2) have a nontrivial diagonal part of order three.
* ²B₂(8) and G₂(4) have nontrivial field automorphisms. D₄(2) has triality. F₄(2) and G₂(3) have the exceptional graph involution. B₃(3) has a diagonal outer involution.
* The remaining B₃(2) ≅ Sp₆(2) has Out=1 and multiplier C₂ ([ATLAS](https://brauer.maths.qmul.ac.uk/Atlas/clas/S62/)).

The [ATLAS sporadic index](https://brauer.maths.qmul.ac.uk/Atlas/v3/spor/) gives precisely three sporadic entries with Out=1 and nontrivial multiplier: [Co1](https://brauer.maths.qmul.ac.uk/Atlas/v3/group/Co1), [Ru](https://brauer.maths.qmul.ac.uk/Atlas/v3/spor/Ru/) and [the Baby Monster](https://brauer.maths.qmul.ac.uk/Atlas/v3/spor/B/), each C₂. In particular all seven sporadics whose multiplier is divisible by 3 (M22, McL, Suz, Fi22, Fi24′, O'N and J3) have an outer involution.

## Tower consequences

For the multiplier-one case the seed splits as S×U in the basin, so a directly indecomposable seed is just S. For any multiplier-two case the only directly indecomposable seeds are S itself, its perfect double cover E, and E *_(C2) C4; the coupled double cover glued to C4 follows E * C4 → S×C2 → S. The proof is the order-two mark shear from the linked criterion: U is abelian, the involution occupies one cyclic coordinate after a change of basis, and any remaining factor splits off. The cyclic unit-group test allows only a coordinate of order 2 or 4.

There is a further computability consequence even without direct indecomposability: one may let the accepting simple terminal *vary with the input*, or merely ask whether **some** complete nonabelian simple group is ever reached. On a complete multiplication table compute G/Z∞(G) and test whether it is nonabelian simple and complete. If not, reject by the no-nilpotent-entry theorem. If it is, this quotient is the only candidate terminal, and the same pointwise-mark/totient decision test applies. This is one uniform algorithm for the union of all complete-simple basins; it is not just an algorithm for a fixed finite menu.
