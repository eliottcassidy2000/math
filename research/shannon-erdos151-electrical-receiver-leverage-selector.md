# Erdős #151: an electrical receiver certificate for arbitrary clique overlaps

This extends the [graphic-matroid receiver selector](https://github.com/eliottcassidy2000/math/commit/6d35ff78e794d3de34d64ec8d513724282810279) replacing an overlap-degree bound with local, named leverage scores. It supplies new sufficient classes, not general #151. The sharp weighted local Ferrers tariff is a separate ingredient and is not assumed to imply this selector.

Let Q be the graph on nontrivial maximal cliques of a finite graph G, where C,D are adjacent if they share a physical pair. A private pair occurs in exactly one maximal clique; a single-share pair occurs in exactly two. A donor is a maximal clique with no private pair. For each receiver D, put a physical candidate graph F_D on V(D), with edges all single-share pairs belonging to D and some other donor C. The item (D,e) has a unique donor C. Choose arbitrary positive edge conductances on each F_D. For e=xy let L_D(e)=c_e R_eff^D(x,y) be its leverage score, or equivalently its inclusion probability in the weighted uniform spanning forest (a spanning tree per nonisolated component).

**Theorem.** If, for every donor C,
    W(C)=Σ_(D,e available to C) L_D(e) ≥1,
then G satisfies Erdős #151: it has a triangle-free spanning subgraph hitting every nontrivial maximal clique, so beta(G)=n−tau(G)≥H(n).

More generally define D0=Σ_C (1−W(C))_+. Then beta(G)≥H(max(0,n−floor(D0))) (interpret H(0)=0). In particular if D0<1 the full inequality holds. The same is true for protected seeded receivers if their permitted one-mark family is replaced by its rank-one matroid; the corresponding inclusion probabilities of a random single available mark replace electrical leverage there. No overlap degree restriction is imposed in this criterion.

## Proof

For a donor subset S define F_D(S) as the candidate edges from donors in S at receiver D. In any spanning forest of F_D the number of its edges lying in F_D(S) is at most the graphic rank r_D(S). Take expectation under the weighted forest law:
    r_D(S) ≥ Σ_(e∈F_D(S)) L_D(e).
Sum over receivers. Physical uniqueness of each (D,e) to its donor gives
    Σ_D r_D(S) ≥ Σ_(C∈S) W(C) ≥ |S|−D0.
Because the deficiency |S|−Σ_D r_D(S) is integer, it is at most floor(D0). The exact Rado-Hall/pruning proof in the linked receiver theorem provides all but that many donors with a triangle-free selector; delete at most one original vertex from each remaining uncovered donor and apply H. When D0<1 no deletion is needed.

The leverage values are elementary finite determinant certificates. For a connected candidate component, deleting one row and column of its weighted Laplacian gives the spanning tree polynomial Z by the matrix-tree theorem. For each physical edge, L_D(e)=c_e (∂Z/∂c_e)/Z; equivalently a ratio of the weighted tree counts with that edge required. This is an exact rational number for integer conductances. Thus the criterion can be audited via local Laplacian Gram/determinant budgets, instead of a potentially exponential list of donor subsets.

## A polynomial-size density-free certificate on clique orders

For unit candidate conductances, Rayleigh monotonicity against the complete unit graph on the candidate component's vertex set gives R_eff(e)≥2/s_D(e), where s_D(e) is that component's size. In particular R_eff(e)≥2/|D|. Consequently
    Σ_D 2 m(C,D)/|D| ≥1   for every donor C
suffices, where m(C,D) is the actual number of single-share physical pairs of C with receiver D. This counts *all* available pairs, not just distinct neighboring clique names; two parallel possible marks have different physical edges and belong to the same donor's list.

If every graph edge belongs to at most two maximal cliques, every pair of a donor C belongs to exactly one other clique. Thus Σ_D m(C,D)=binom(|C|,2). It follows that every such graph satisfying
    |D| ≤ |C|(|C|−1)
for every donor C and each of its receivers D satisfies #151, at arbitrary overlap degree. In particular all edge-linear maximal-clique overlap graphs with clique number at most SIX satisfy #151. If all nonprivate cliques have order at least r, the clique-number threshold is r(r−1), e.g. 12 for r=4 and 20 for r=5. When a large receiver has isolated unused physical vertices, its effective component size rather than |D| can be used; the criterion is often stronger.

Even without edge-linear overlap, a one-target donor with at least half as many single-share pair choices as its receiver has vertices passes this local score test. This describes a genuine new route for the degree-five one-target collisions. It does not assert every one-target donor meets that bound.

## Exact completeness of adjustable conductances

The sufficient electrical condition has a near-necessity interpretation: the Rado rank inequalities hold if and only if for every ε>0 there are positive rational local conductances with W(C)≥1−ε for every donor. One direction follows by integrality with ε<1/(#donors). For the other, a Rado independent transversal selects one physical edge per donor, all chosen edges forming a forest at each receiver. Extend each chosen forest to a spanning forest basis of its candidate graph. Assign weight T to basis edges, 1 to all others. As T→∞ the prescribed full basis is the unique highest weight monomial, so every chosen edge has inclusion probability tending to 1. Finite integer T suffices. This does not assume an exact interior optimizer or require a nonconstructive limit: the forest basis can be obtained by the ordinary finite matroid-transversal algorithm.

Thus a local distribution of determinant weights yields the same integer certificate as the global rank condition, even though a particular choice of unit weights may fail. This is a genuine gluing principle; it does not collapse arbitrary maximal-clique incidence systems to graphs of small degree.

## Archive transfers

- [March gammoid/odd-cycle obstruction](https://github.com/eliottcassidy2000/math/commit/8b687d7bebde6b0f245b90b3089c0c9f610decfc): select genuine graphic-matroid forests, not the nonmatroid family of arbitrary triangle-free marked sets.
- [Rooted-forest weight and named boundary overlap](https://github.com/eliottcassidy2000/math/commit/60dfaba2c95a5f1ccab5f2d6bcfe25ef9f2313af): keep rank/tension certificates on named endpoints. Here the expectation of a physical forest pays every receiver cut simultaneously.
- [July weighted Ferrers equality/defect geometry](https://github.com/eliottcassidy2000/math/commit/34bd02406bd70c9b9dbc431030e68aa36fc141a1): a scalar average is insufficient for a global gluing theorem unless it dominates every relevant local rank cut; the spanning forest probabilities provide exactly that domination.

General #151 remains open. In particular a graph where multiple donor cliques have only multishare pairs may require the separate protected-cluster constructions, and an all-receiver sufficient theorem does not resolve those cases.
