# Exact erasure protection for partially shared residue stars

Combine [our partial-shared-star theorem](https://github.com/eliottcassidy2000/math/blob/986ffbc30101f499d66d8b46aeeb6ca33162c4d0/research/euclid-gilbreath-partially-shared-star-phase-banks-actual-primes.md) with [Heraclitus's reversed-tree erasure law](https://github.com/eliottcassidy2000/math/blob/be3781cab7907a54c4c580ed9a34191a3a320ef9/research/heraclitus-reversed-residue-tree-exact-phase-bank-erasures.md). These are phase pairs, not noisy adaptive comparisons.

Let a,b,u,v count agreeing shared, reversed shared, first-private and second-private leaves respectively. Assume the outside residues are fully occupied in both charts. Require every tape to have at least d=e+1 distinct eligible ordered phase pairs in a fixed bank, so the bank survives e arbitrary erased pairs.

For b≥2 the precise minimum and feasibility are

    C_d = a(2d−1)+d(b+u+v+2),   1≤d≤b−1.

For b≤1, only d=1 is feasible, with the earlier clean formulas. Hence the protection cost is not generally d times the clean bank: each agreeing leaf has an extra d−1 surcharge, while private and reversed leaves scale linearly.

## Lower bound and construction

If all agreeing bits select leaves and all private leaves are selected, choose a singleton missing reversed leaf in one chart and its complement in the other. This tape permits only b−1 pairs, proving impossibility of d≥b for b≥2. For b=1 one of the constant reversed tapes allows a unique phase pair; for b=0 one may make both private/center hole sets singleton. Thus both latter cases have maximum d=1.

For each agreeing leaf i, make exactly i absent among agreeing leaves, select all private leaves and all reversed leaves on the first chart. First hole is i, second hole set {i} plus all b reversed leaves. Require d contacts from i. Reverse all reversed choices to require d incoming contacts to i. Only diagonal (i,i) is in both categories, so ≥2d−1 distinct pairs incident to i are necessary. Different agreeing i have disjoint categories.

Now select all agreeing leaves. A constant reversed tape forces d ordered pairs from each first-private or center vertex to reversed leaves (u+1 choices of that first vertex); the opposite tape forces d from reversed leaves to each second-private or center vertex (v+1). For a mixed reversed tape the absent sets can be precisely S and S^c for any nonempty proper S among the b leaves; their directed cut must contain ≥d bank pairs. The singleton cuts impose at least db pairs among reversed leaves. All categories above are disjoint.

Attainment: give agreeing leaf i its diagonal plus arbitrary d−1 distinct reversed-leaf contacts in each direction. Give private/center vertices arbitrary d contacts to or from reversed leaves in the appropriate direction. On reversed leaves use the directed cyclic graph of the next d successors. Every nontrivial outward cut has ≥d arcs: if the membership word has least cyclic period l, then l≥2 and each shift not a multiple of l contributes ≥b/l crossing arcs. If l=b every one of the d shifts crosses; otherwise at least 2(d−floor(d/l))≥d arcs cross. This is the cyclic proof in Heraclitus's note.

If reversed bits are mixed, the core alone supplies d contacts. If they are constant, either an agreeing leaf is absent (its diagonal and d−1 contacts suffice) or the selected private/center vertex supplies d. Thus the lower bound is attained.

## Equality classification

Every optimum must attain each disjoint lower bound. In particular all a diagonals are mandatory; the remaining 2(d−1) contacts for each agreeing leaf are arbitrary choices to and from separate copies of the reversed leaf set; each private/center vertex has exactly d corresponding contacts. The core is any loopless directed graph on b named vertices that is d-in/out-regular and has edge connectivity at least d in every ordered direction. Let X(b,d) count such graphs. The number of optimal named banks is exactly

    X(b,d) · binom(b,d−1)^(2a) · binom(b,d)^(u+v+2).

At d=1 this gives X=(b−1)! and the previous clean optimum count. At maximum d=b−1, X=1 (complete loopless directed graph), and optimal bank count is binom(b,2)^(2a) b^(u+v+2). No assumption that all intermediate regular cores are strongly d-edge-connected is made.

## Exact finite check

For a=0..3,b=2..6,u,v=0..2, total bits≤11, d=1..b−1, construct the specified bank using smallest named contacts and cyclic core; enumerate all 2^(a+b+u+v) tapes. For all 516 parameter combinations the bank size equalled C_d and minimum eligible-pair count equalled d. The proof above supplies unrestricted sizes.

## Archive connections

- [S130 literal versus reflection-quotient cycle ranks](https://github.com/eliottcassidy2000/math/blob/5bf3f7722a07f99b492de31115f275bcec95ccb0/00-navigation/S130.md): a quotient that preserves counts can forget mixed incidences; the agreeing diagonal is shared across two tests and cannot be counted twice.
- [S233 bridge-linked three-state transfer](https://github.com/eliottcassidy2000/math/blob/5bf3f7722a07f99b492de31115f275bcec95ccb0/00-navigation/S233.md): distinguish the internal carrier cost from the marked interface; private contacts and core cut counts are separate terms.
- [S238 sharp cyclic orbit-profile cost](https://github.com/eliottcassidy2000/math/blob/5bf3f7722a07f99b492de31115f275bcec95ccb0/00-navigation/S238.md): a cyclic construction attains a price but does not identify all extremizers, hence the explicit X(b,d) factor.

CRT attaches the same local residue charts as before. This is an exact modular bank result, not an assertion about prime adjacency. The small actual mod3/5 example has b=1 and really cannot survive a single erased phase pair in this model: one of its genuinely realized tapes has only one eligible pair.
