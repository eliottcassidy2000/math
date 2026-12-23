# What survives the tournament correspondence on five names?

**PROVED.** On the whole space of binary square matrices of order five up to simultaneous relabeling, the minimum number of pairs in a bijection to the signed dual that disagree on at least one of the two predicates $3\mid|\mathrm{Aut}|$ and $5\mid|\mathrm{Aut}|$ is **four**. All four can be placed in the two constant-diagonal tournament strata. We also determine which orbit splits in an $A_5$ step can erase a negative edge sign.

## Inheritance and the action

[CITED, Royle et al.](https://link.springer.com/article/10.1007/s10801-022-01197-0) proved von Brömssen's conjecture on the equal numbers of unlabeled tournaments and even graphs. The sign counts oriented edges sent against their reference direction. The edgeless graph admits every odd vertex permutation with **positive** edge sign. The complete graph gives the vertex sign in every size, by counting inversions.

Use [THM-4721, Theorem W](../01-canon/theorems/THM-4721-twisted-burnside-on-odd-fixed-point-sets-sylow-refinement-of-even-graphs-and-tournaments-components-walsh-basis.md), the [decorated lattice](../05-knowledge/results/session90_even_graphs_odd_descent_20261029/even/FOURIER_LATTICE.md), the [three matrix parities](../05-knowledge/results/even_graph_equidecomposition_matrix_parity_20261208/README.md) and the [prime-local matching and cokernel](../05-knowledge/results/prime_local_walsh_bijection_20261020/README.md). In particular, the joint obstruction for tournaments alone at five is inherited. [THM-4722](../01-canon/theorems/THM-4722-no-equivariant-bijection-tournaments-even-graphs-for-every-n-sylow-hall-violator.md) and the [ten-name cyclic counterexample](../05-knowledge/results/c15_symmetry_counterexample_20261020/C15_ORDER_TEN_COUNTEREXAMPLE.md) concern different strengthening attempts.

Here $S_n$ acts on both axes by the **same** permutation. In a matrix $M$, keep the diagonal and the colors $00,11,D$ of unordered off-diagonal pairs. The set $D$ consists of disagreements. On it orient $i\to j$ when $M_{ij}=1$. Equal bits carry no direction. For one orbit of this decoration, fix a representative and let $G$ be its stabilizer. The primal objects are orientations of $D$. The dual objects are subsets $X\subseteq D$ for which **every member of $G_X$** has positive sign on $X$. Equivalently there are four off-diagonal colors $00,11,D\setminus X,X$ with the last signed. This last condition uses the joint stabilizer with the other colors. A blank diagonal and $D=K_n$ recover the original question.

## Odd coefficients as a test for retained symmetry

For any finite odd abelian group $A$, give both labeled modules coefficients in $A$. For $X\subseteq D$ the Walsh function of an orientation is $(-1)$ to the number of reversed reference edges of $X$. Permutations act on this basis by signed permutation, the sign on a stabilizer being precisely the edge sign. The transform is invertible since its transpose times itself is $2^{|D|}I$. Thus it identifies the invariant modules and also their quotients by the images of the norm $\sum_{g\in G}g$. On a signed orbit with a negative stabilizer there are no invariants, since twice a coefficient can vanish only at zero. Otherwise choose coherent signs. An invariant has a single free coefficient, and the norm of one basis vector has coefficient $|G_x|$ up to sign. Hence both sides give isomorphic groups

$$
\bigoplus_{\text{surviving orbits }[x]} A/|G_x|A .
$$

This holds separately in **every** decoration stratum. Invariants alone give equal counts with any nontrivial odd $A$. For $A=K_{2i-1}(\mathbf F_2)$ the summand is cyclic of order $\gcd(2^i-1,|G_x|)$ by [Quillen's formula](https://homepages.math.uic.edu/~mholmb2/Ktheofin.pdf#page=1). This is a coefficient change in the inherited Walsh argument. No functor from graphs to algebraic $K$-theory is assumed.

On five names the $K_{61}$ quotient vanishes since $\gcd(2^{31}-1,120)=1$. For $K_{63}$ both 3 and 5 appear once. The two primary dimensions therefore count the two symmetry predicates separately. Group isomorphism can exchange a single cyclic 15 summand with one each of orders 3 and 5, losing their co-occurrence on a named orbit. The same issue occurs already at $K_7$.

## Counting and locating every necessary discrepancy

| Action on five names | Neither | 3 only | 5 only | Both | Total |
|---|---:|---:|---:|---:|---:|
| Binary matrices | 291144 | 812 | 8 | 4 | 291968 |
| Signed dual | 291146 | 810 | 6 | 6 | 291968 |
| One constant-diagonal tournament stratum | 7 | 4 | 1 | 0 | 12 |
| Its even graphs | 8 | 3 | 0 | 1 | 12 |

*Proof.* On ordered coordinates the cycle counts for permutations of types $1^5,2\,1^3,2^2\,1,3\,1^2,3\,2,4\,1,5$ are respectively $25,17,13,11,7,7,5$. Burnside gives
$(2^{25}+10\cdot2^{17}+15\cdot2^{13}+20\cdot2^{11}+50\cdot2^7+24\cdot2^5)/120$.

For $p=3,5$, an orbit with $p$-symmetry meets the fixed set of a chosen $C_p$ in one normalizer orbit. Indeed the two copies of $C_p$ in a common stabilizer are Sylow there and can be conjugated inside it. At five a fixed matrix is circulant, with two diagonal choices and six binary necklaces on its four nonzero offsets under multiplication by 2. At three, the normalizer modulo $C_3$ has two independent flips. One reverses the offsets within the triple. The other exchanges the two singletons, interchanging the two cross rows and two cross columns and halving the four singleton-square cells to two orbits. Burnside on the eleven bits gives $(2^{11}+2^{10}+2^7+2^6)/4=816$. The quotient above is therefore
$C_3^{816}\oplus C_5^{12}$ on either side.

Both primes force the stabilizer to contain $A_5$. Indeed its intersection with $A_5$ has order divisible by 15. Order 30 is impossible by generation of $A_5$ by 3-cycles, and order 15 would normalize a Sylow five inside $A_5$, whose normalizer has order 10. Double transitivity now forces a constant diagonal and a constant off-diagonal color. There are two ordinary choices off-diagonal. On the dual side three survive, since $X=K_5$ fails on transpositions. This proves the first two rows. On the tournament stratum the count is $(2^{10}+20\cdot2^4+24\cdot2^2)/120=12$ by Burnside, as elements of even order cannot fix a tournament. The four choices of a $C_5$-fixed tournament are a single normalizer orbit. The 16 fixed by $C_3$ are four normalizer orbits since the quotient of order four acts freely. Only the empty graph has both primes on the surviving dual. This gives the last two rows.

Outside the two specified strata both-prime counts agree stratum by stratum. The two marginal counts and the totals then force all four cells to agree. Within each exceptional stratum match the equal parts of the columns arbitrarily, leaving one 3-only and one 5-only object opposite one neither and one both. Half the global sum of absolute column discrepancies gives the matching lower bound four. This is an unrestricted pairing of types. It imposes no Walsh support or equivariance requirement. $\square$

**Generalization.** Allow $z$ off-diagonal symbols and $h$ separate diagonal colors. A pair of different symbols has an unordered name, and choosing which way round they occur is the only orientation bit. Exactly $h\binom z2$ constant-name strata have the preceding defect. In every other stratum the same double-transitivity proof forces equality in the joint cell. Thus the minimum is $2h\binom z2$.

## How far must a single alternating quotient split?

In the supplied manuscript §6 consider $N\triangleleft H$ with $H/N=A_5$, acting by relabeling on decorated graphs. Use as point $x$ the **whole decorated object**. The edge sign at $x$ is a character of $H_x$. Say that restriction repairs it when it is nontrivial there but trivial on $N_x$.

**Proposition.** Let $w$ be the number of $N$-orbits in $Hx$. A repair requires $w\in\{6,10,15,30\}$. On five vertices in the natural $A_5$ action with $N=1$ the possible widths are exactly $6,10,30$. Width 15 first becomes possible on six vertices.

*Proof.* Put $J=H_x/N_x\le A_5$. We have $w=[H:NH_x]=60/|J|$. A repairing sign descends to a surjection $J\to C_2$. The even divisors of 60 give possible orders $2,4,6,10,12,20,30,60$. Order 20 would normalize a Sylow five, and 30 is impossible as above. The full group and a subgroup of order 12 have no such quotient. For the latter, an orbit of size five is impossible and a split $2+3$ has even stabilizer of size at most six, so the subgroup fixes a letter and equals $A_4$. Both $A_4,A_5$ are generated by 3-cycles. In particular the transitive steps counted by $\lambda$ preserve sign triviality in both directions. A split into five also preserves it.

On five names use a pentagon at width six, a triangle with two isolates at ten, and a path on four vertices with an isolate at thirty. Respectively a reflection reverses five cycle edges, a double swap reverses one triangle edge in parity, and reversal of the path flips three. Their alternating stabilizers have orders 10, 6 and 2. For width 15 a Klein four fixes a letter and acts regularly on the other four. Each invariant edge set is a union of the star and three perfect matchings on the four. Edges of the star point outwards and on each matching an involution either exchanges the edges or reverses both. Every such sign is positive. Fewer than five vertices cannot support an $A_5$ section of a permutation group. On five vertices the only possible step is $A_5$ over 1 since $S_5$ has no normal subgroup of order two.

On six vertices take the conjugation action on the six Sylow fives of $A_5$. A Sylow five fixes its own point and permutes the other five transitively, since each normalizer contains just one Sylow five. The action is doubly transitive. Mark a single edge. Its orbit has size 15 and the ends can be exchanged, giving the missing sign. $\square$

There is a concrete reason to retain these six markings. Each Sylow five on five names specifies an unordered pair of complementary pentagons, by its two inverse-pairs of generators. Its normalizer in $S_5$ acts on these by the four multipliers, with 2 exchanging the two and $-1$ reflecting each. All 12 labeled pentagons split into two alternating orbits of six. This is the same quarter turn as the order-five component of the doubling experiment.

**FINITE-EXACT.** Run `python3 04-computation/experiments/royle_k_five_names.py`. The [script](../04-computation/experiments/royle_k_five_names.py) tests both sides on all labeled objects fixed by the chosen 3- or 5-cycle, using all 120 permutations and filling in the neither cell from the total. On all $2^{10}$ graphs the alternating action has respectively 2, 4, 10 odd-sign orbits of widths 6, 10, 30. The proposition concerns the stabilizer of a decorated object. A transitive step at some other point in the isomorphism algorithm alone gives no sign conclusion for this object.

