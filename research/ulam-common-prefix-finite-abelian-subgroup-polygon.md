# The common-prefix entropy polygon for finite abelian fibers

The [weighted rank-polygon result](https://github.com/eliottcassidy2000/math/blob/0d1974a80a5171248cb661664098b49570e204a5/research/ulam-optimal-common-prefix-entropy-rank-polygon.md) has an exact extension from scalar linear marks to arbitrary homomorphism-valued marks of a finite abelian group. In particular the group can have p-power torsion, so one need not discard mixed-precision marks to apply the bound. The upper bound still applies to nonlinear and randomized reports. This uses [Michael Christ's sharp finite-group Hölder–Brascamp–Lieb constant](https://arxiv.org/pdf/1307.8442), Theorem 1.1, not a claim that nonlinear guards preserve the supplied fiber.

Let X be uniform on a finite abelian group G, let φ_i be marked group homomorphisms, and use arbitrary nonnegative weights w_i. On n independent copies let A_i=φ_i(X^n) denote the entire i-th output. For H≤G define
```
cost(H) = log [G:H],
value(H) = sum_i w_i log [φ_i(G):φ_i(H)].
```
Any common report B with entropy at most n b satisfies
```
sum_i w_i I(A_i;B) <= n C(b),
```
where C is the upper concave envelope of the cost–value points (allowing cost at most b). A quotient report X+H hits its point exactly: the posterior is uniform on a coset of H, and the marked image is uniform on the corresponding coset of φ_i(H). Mixing these reports on separate replicas attains the envelope whenever the fraction of replicas is integral, and asymptotically in general. Thus the result is an exact rate curve, not a claim about every finite entropy budget or a fixed alphabet bound.

## Sharp entropy inequality and tensorization

For s_i in [0,1], the primary HBL theorem gives, for every distribution Z on G,
```
H(Z) − sum_i s_i H(φ_i Z)
  <= max_H [log |H| − sum_i s_i log |φ_i(H)|].
```
Indeed apply the norm inequality to the functions given by the image probabilities to powers s_i (omit s_i=0). Their respective norms are one. The elementary log-sum variational inequality for the original probability distribution then gives the displayed inequality. Subgroup-uniform distributions attain the right-side candidates. The same statement for s_i≥0 without an upper bound follows by conditioning on any output with s_i>1: its entropy has combined coefficient 1−s_i, which is nonpositive, and conditioning lowers all other output entropies. The conditional cells lie in translates of ker φ_i. Iterate on the restricted groups until all remaining exponents are at most one. The candidate subgroup values in these restrictions are included in the displayed maximum.

For a supporting price λ>0 apply the inequality with s_i=w_i/λ to X_j conditional on B and the preceding full coordinates X_(<j). Summing uses the chain rule for X^n and the inequality
```
H(A_i|B) >= sum_j H(φ_i X_j | B, X_(<j)).
```
Rearrange and use I(X^n;B)≤H(B). This gives each supporting affine upper bound λ b + max_H(value(H)−λ cost(H)), per replica. Infimize over λ, with λ=0 obtained by continuity. Uniformity is required of the initial group/fiber, not of the posterior cells. This is why nonlinear reports cannot improve the asymptotic envelope.

## The same ordered bank works across the curve

In the finite dual group let U=H^perp and V_i=(ker φ_i)^perp. Cost is log |U| and marked value is W(U)=sum_i w_i log |U∩V_i|. The latter is supermodular: (U∩V_i)+(U'∩V_i) is contained in (U+U')∩V_i, and their intersection is (U∩U')∩V_i. Log size is modular on subgroup sums and intersections. Consequently the maximal subgroup optimizing W(U)−λ log |U| is unique and the maximal optimizers are nested as λ decreases. Explicitly the aggregate change on replacing X,Y by X∩Y,X+Y at λ≥μ is nonnegative: the W change is nonnegative, and the price term adds (λ−μ)(log|X|−log|X∩Y|). The same successive quotient refinements therefore realize every vertex; at intermediate budgets extend one replica at a time. At most one partially extended replica accounts for at most one full replica of marked value. For a p-group, intermediate refinements may be broken into index-p steps, so this is an ordered digit bank, not an unrelated choice of subgroup at each rate.

When G is a vector space over F_q and the marks are F_q-linear, a maximal optimizer in the dual is fixed by all scalar units by uniqueness, so the subgroup can be chosen F_q-linear. This recovers the single-mark formulation and also covers whole marked subspaces. In a finite cyclic p-power packet, by contrast, forcing vector-space ranks would lose the actual filtration.

## A two-depth example

Take G=Z/p² × Z/p, and mark x, x mod p, and x+p y, all with unit weight and entropy in base p. Revealing x mod p has cost 1 and value 3: it is shared by all three marks. Revealing the whole x has cost 2 and value 4. Revealing both coordinates has cost 3 and value 5. These are optimal at those integer costs. For cost 1 the value is at most 3 since each intersection has length at most 1. At cost 2 no subgroup can contain both length-two cyclic marked dual groups: together they generate the length-three dual. Thus value 5 is impossible there, and the displayed quotient attains 4. The resulting frontier has slopes 3 then 1. It reads the common low digit first without treating the two higher reads as the same digit.

For the [divided-seam affine preimage](https://github.com/eliottcassidy2000/absolute-shtuka/blob/9c2bd2fed297576ae3f4238741f74f9ce1371322/sources/project11-divided-preimage-fiber-rank-ledger.md), this applies if a supplied fixed-depth frame really leaves a uniform coset of a finite abelian kernel and the retained divided outputs are homomorphisms on it. Translate once to its kernel; exact coordinate dimensions or Smith lengths compute the subgroup points. It neither builds the common Lean frame nor applies unchanged after a nonlinear guard.
