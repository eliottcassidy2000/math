# Erdős #151: literal ternary fourth-leg lifting and mixed-page slack

2026-12-22. Follow-on to [our four-page signed even-cycle closure](https://github.com/eliottcassidy2000/math/blob/fedc1d39b7f54de7e3bffb45f5b2c779f8bd7710/research/erdos151-signed-four-core-closure-thomassen-even-cycle.md) and Euclid's independent physical arity gain. This retains arbitrarily many actual all-heavy triangles rather than assuming there are none.

**New unconditional subclass.** Every K4-free graph with page cap four in which every literal all-heavy triangle has only three-page edges admits a red/blue triangle-NAE edge coloring, hence satisfies Erdős #151. No degree bound and no disjointness assumption on these literal triangles. In particular a minimal obstruction in the four-page regime must have a literal all-heavy triangle containing a four-page edge. More generally a clause-local reciprocal tariff and slack test below allows many mixed three/four-page literal triangles as well.

## 1. The literal fourth leg and its exact occurrence budget

Let F be the signed formula after exact light-dual elimination. The only clauses of width three are actual all-heavy triangles; all other retained clauses have width >=4. Define d_e as the number of distinct retained clauses containing a heavy variable e, t_e as the number of its literal ternary clauses.

For a ternary NAE(a,b,c), introduce a fresh bit z and replace the clause by

    NAE(a,b,c,z) AND NAE(a,b,c,NOT z).

This is logically equivalent after existential elimination of z. If a,b,c are all equal then precisely one of the two clauses is false for either z. Otherwise both clauses are true for either z. Thus the actual extension multiplicity is 2 for every admissible old ternary word and 0 for every inadmissible one. This is a literal hidden fourth coordinate, not a geometric analogy alone.

Every new clause has at least four distinct variables; old variable e now occurs exactly d_e+t_e times, and each new z occurs twice. Consequently if d_e+t_e<=4 for every e, our signed width-four/occurrence-four theorem proves satisfiability and reconstructs a physical coloring. This already permits arbitrarily many literal triangles, for example edge-disjoint all-heavy triangles on only three-page edges. It is useful even for a four-page edge with a missing or contracted redundant page: test actual d_e, not raw page count.

## 2. Improve the budget: charge actual clauses but retain the balanced blocks

The fourth-leg duplication is convenient but not necessary. Use the original contracted clauses and define the reciprocal incidence load

    r_e = sum_{C contains e} 1/|C|,

where C denotes the simplified signed clause, not its raw boundary multiplicity. Every clause distributes unit mass over distinct names. Suppose r_e<=1 for all variables. Then Hall gives a distinct representative for every clause. In the matched digraph, draw arcs from each representative to all other variables in its clause, carrying the XOR bit that makes the two signed literals differ.

In a terminal SCC consisting entirely of matched representatives S, the corresponding |S| clauses have all their variables in S. Their unit loads sum to |S| while each variable in S has total load at most one. Thus every variable in S has r_e=1 and receives no occurrence from any outside clause. This fact is stronger than just counting the number of incident pages. If every clause in such a terminal SCC has width >=4, then the page cap four forces exact degree four on both sides of its incidence graph, and the weighted Thomassen even-cycle argument from the preceding note applies.

In particular a ternary clause containing even one variable with r_e<1 cannot appear in an all-matched terminal SCC, regardless of the matching. Therefore the conditions

    r_e<=1 for every e;
    each literal ternary clause has a variable e with r_e<1

are sufficient. They allow occurrence budgets d_e+t_e>4 and mixed physical page types. For example a four-page variable in one literal triangle and three other clauses of widths 4,5,5 has r_e=1/3+1/4+2/5=59/60<1. Widths 4,4,6 give exactly one (boundary case); 4,4,7 give slack. The charge is on actual contracted clause widths, so a vanished tree component or repeated name is automatically reflected.

This can be stated with arbitrary nonnegative incidence tariffs instead: row sums one, column sums <=1, all actual row incidences strictly positive, and every ternary row has at least one slack column. The SCC proof is identical. If working with an unnormalized raw tariff, any strict row surplus can be normalized, creating a strict discount at each variable touched. This is the exact issue that our earlier endpoint-split page prices tracked in the maximum-degree-eight proof.

## 3. All-three-page literal triangles: no disjointness required

Assume every literal all-heavy triangle contains only three-page edges. An edge with three pages has d_e<=3 and every retained row width >=3, hence r_e<=1. It can have r_e=1 only if it occurs in exactly THREE retained literal triangles, i.e. all three of its original physical pages. A four-page edge belongs to no literal clause under the hypothesis, hence every retained clause touching it has width >=4, so again r_e<=1.

Take any full matched terminal SCC. If it contains a literal triangle, each of its variables is three-page and saturated by the preceding argument. Each of those variables therefore belongs to exactly three actual literal triangles and no other clauses. In an all-matched terminal SCC every variable is matched to some clause; along every outgoing arc from a variable on a literal triangle its own matched clause must again be literal and all its other variables are three-page. Because the SCC is strong, every variable of that SCC is reached this way. Consequently the entire SCC consists of literal triangles on three-page edges. Those are all original pages of the edges; there are no extra triangles in the subgraph formed by these edges, and they do not occur in any projected clause outside the SCC (by load saturation). It is an isolated physical all-three-page component.

Apply the team's established [all-three-page K4-free selector theorem](https://github.com/eliottcassidy2000/math/blob/96c90237a604ebd875d9570f9c980a1c19e62928/research/shannon-erdos151-all-three-page-graphs-heawood-fragment-exclusion.md) to assign that component's edge colors. All other terminal SCCs consisting of matched representatives have no literal clauses, so apply the weighted even-cycle proof. Unmatched sinks can be assigned freely. From all these root sets, propagate along arcs decreasing distance to a root (each representative outside the roots picks one unequal pair in its clause); all clauses satisfy NAE. Lift the low components. The resulting red spanning graph meets every maximal clique of at least two vertices and is triangle-free, proving tau(G)<=n-H(n).

No disjointness or maximum vertex degree restriction was used. The physical all-three-page theorem is an existing team result, not a newly proved claim here. Thus the new result uses both genuine selected-cycle parity and physical triangle geometry.

## 4. Mixed literal triangles and precise residual condition

The preceding argument also covers any page-cap-four graph satisfying r_e<=1 for all variables and with this one exception policy: every literal triangle containing a four-page edge has *at least one slack variable*, r_e<1. Indeed no such mixed literal row can occur in a saturated terminal SCC. The remaining literal SCCs then use only three-page edges and are handled exactly as in §3. Other terminal SCCs use Thomassen. This is an explicit extension of the degree-eight tariff method to a new family, rather than a classification of all degree-nine graphs.

Thus in a putative four-page counterexample, after exact low-tree projection either
(i) some variable is overloaded in the reciprocal clause tariff; or
(ii) there is a literal triangle containing a four-page edge in which all three loads equal one.
The second alternative is a necessary possibility, not itself sufficient for failure and not a claim of exact minimality. Together with physical normalized collar work, this directs the next audit toward actual mixes of one literal and short nonliteral rows. In particular a physical high-four edge's residual three pages all producing four-name rows is overloaded (1/3+3/4=13/12); long tree growth can pay the deficit.

## Historical splices

- [S672 recursive fourth face and coloring](https://github.com/eliottcassidy2000/math/blob/475a23e7d9a102482da5d7dd1568a2f27b0c6f84/07-reflections/recursive-fourth-face-coloring-s672.md) distinguishes the boundary state from its extension rule. Here the fourth Boolean coordinate has an exact paired extension law, and the tariff determines when it can be introduced safely.
- [June two-branch LRC14 obstruction](https://github.com/eliottcassidy2000/math/blob/475a23e7d9a102482da5d7dd1568a2f27b0c6f84/07-reflections/lrc14-two-branch-obstruction-helly-codex-20260628.md) intersects the two named branch failures instead of aggregating their counts. The paired clauses distinguish the two complementary z branches and forbid both only for a truly monochromatic triple.
- [S662 sum/product/fraction trinity](https://github.com/eliottcassidy2000/math/blob/475a23e7d9a102482da5d7dd1568a2f27b0c6f84/07-reflections/pi-sum-product-fraction-trinity-s662.md) retains both local factors and a recursive boundary. Here the reciprocal sum supplies matching, signed clause factors supply the actual bit obligations, and the rooted cycle/forest lift supplies the missing reconstruction.

The 3-to-4 completion, signed-cycle decoder, and reciprocal charge are now literal operations within the physical selector program. This is a proof of a further subclass, not the full Erdős conjecture.
