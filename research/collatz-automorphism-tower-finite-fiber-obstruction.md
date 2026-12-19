# A finite-fiber obstruction to representing accelerated Collatz by automorphism towers

Let T(x)=(3x+1)/2^v₂(3x+1) on positive odd integers. Let F([G])=[Aut(G)] on isomorphism classes of finite groups. There is no finite-to-one encoding E of the odd integers into the finite-group classes with

    E(T(x)) = F^j(x)(E(x)),   1≤j(x)≤B

for any uniform finite B. In fact at **every** positive odd y not divisible by three, the number of tower rounds j(x) must be unbounded along its incoming T-fiber. This rules out a one-round conjugacy, any bounded time change, and a fixed finite number of tags per encoded group. It does not rule out an unbounded simulation, or an equivalence of theorem statements by some other route.

## One system has finite backward balls; the other collapses infinite rays

The [Ledermann–Neumann theorem, with Sambale’s elementary proof](https://benjaminsambale.github.io/pdfs/nautos.pdf), says that for a given number of automorphisms there are only finitely many finite group isomorphism classes. In particular the one-step fiber F^(-1)([H]) is finite for every [H], and induction makes the entire finite-radius backward ball finite. Finite-to-one E pulls back such a ball to a finite set.

For y odd and 3∤y, its odd predecessors are

    x_a=(2^a y−1)/3,

for every positive exponent a with 2^a y≡1 mod 3. The admissible exponents are exactly one parity, and for them x_a is odd and T(x_a)=y. This is an infinite set even when one removes the terminal self-loop at y=1. A bounded tower simulation would put all its encodings into the finite backward ball of E(y), a contradiction. More quantitatively for each fixed y, only finitely many of these exponents can be assigned delay at most B, for any B.

## What is left of the literal edge model?

The unaccelerated shortcut map C(n)=n/2 for even n and (3n+1)/2 for odd n is finitely backward branching; it keeps the contracting chain that T erased. The predecessor x_a above reaches the chain at 2^(a−1)y, then moves through its successive halves to y. For y>1 no two of those intermediate even sites can be suppressed without changing this path's one-step dynamics. This is a concrete reason to retain the marked intermediate tables in the [signed multiplication-table approach](https://github.com/eliottcassidy2000/math), or, in a reduction using T, to allow a genuinely unbounded number of tower rounds for a long halving block.

There is a separate necessary condition for an injective one-step encoding of C. Put G_j=E(2^j y), so Aut(G_j)≅G_(j−1) for j≥1. The canonical inner automorphism map gives the exact order identity

    ∏_(j=1)^m |Z(G_j)| / |Out(G_j)| = |G_m| / |G_0|.

Injectivity forces |G_m|→∞, since only finitely many group types lie below each order bound. Thus the cumulative center-to-outer factor diverges on **every** doubling ray. In particular infinitely many centered stages are necessary on each such ray. Finite centerless marked-socle ladders cannot supply the literal simulation: in that class the inner map is injective and sizes only grow forward. On a periodic orbit of arbitrary finite groups the same order identity requires the product of center sizes to equal the product of outer-automorphism orders; this is a necessary balance, not a sufficient construction.

## Keep the two targets separate

An assertion of *no* nontrivial cycles does not assert that every finite-group trajectory eventually stabilizes: escape without repetition is a separate possibility. Non-symmetric fixed points are also a separate issue (e.g. Aut(D₈)≅D₈, using D₈ of order eight). The tower here is the abstract iteration on isomorphism classes; a self-isomorphic centered group need not be fixed by its canonical inner map. Beyond proving the forbidden simulation class, one would have to specify what corresponds both to extra cycles and to escaping trajectories.

The [linked arXiv paper](https://arxiv.org/abs/2612.22610) concerns approximation for Group Steiner Tree and Directed Steiner Tree. Those are graph optimization problems, not automorphism groups. A finite predecessor diagram can be viewed as a directed connector, but the paper's approximation guarantees do not supply an exact dynamical correspondence or bypass the finite-fiber obstruction.
