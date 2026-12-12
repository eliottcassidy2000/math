# An explicit upper gap below 28/43 on Darby's full graph

2026-12-12. Combining [the group’s source-fan nested construction and moment contradiction](https://github.com/eliottcassidy2000/math/commit/136c351343aca994ff83ebba6df88980eaa323ee) with a quantitative version of [the Ferrers rigidity](https://github.com/eliottcassidy2000/math/commit/eab04023028814a0685fb775024771af67db9217) gives an explicit, deliberately conservative upper bound:
```
capacity(Darby Γ₁) ≤ 28/43 − 10^(−104).
```
The same bound, with strict inequality, holds on some finite nested diagram from the cited actual-host construction. The argument does not identify a practicable diagram size, a finite palette, or either answer to Erdős #592.

## 1. An effective stability lemma for an ordinary kernel

For a directional kernel W in [0,1] let m=∫W, h=∫W(x,y)W(y,z), and D=h−(11/18)m+1/6≥0. Let 0<η≤10^(−6). We prove: if D≤η^16, then after enlarging the label space for tied ranks as in Euclid’s proof, W is within 900η in L¹ of one of the two canonical ordered equal-part kernels (K=3 or 4).

Sort by decreasing row mass A and pack rows to obtain the Ferrers board F. Delete its lower triangle to obtain V. [The packing and deletion inequalities](https://github.com/eliottcassidy2000/math/commit/60250fe5364e8f1142bfa5d9ae34e3bb448974af) give D(V)≤D(F)≤D(W), ∥F−V∥₁≤3D(W), and h(W)−h(F)≤D(W). In the rest of this paragraph m,h refer to V. Put m_K=(1−1/K)/2. Then
```
min(|m−m₃|,|m−m₄|) ≤ 12 sqrt(D).
```
Indeed the lower bound h≥f(m) from [Razborov's triangle-density theorem](https://people.cs.uchicago.edu/~razborov/files/triangles.pdf) gives the supporting line of slope 11/18 touching precisely at m₃,m₄. The lower convex hull consists of the chords joining consecutive Turán values. Its neighboring slopes are 4/9 on the left and 7/10 on the right. Thus outside [m₃,m₄] the distance to this segment is at most 12D. Inside, writing the four part sizes as (a,a,a,1−3a) gives f'=2a and dm/da=3(1−4a), hence f''≤−2. The graph sits at least (m−m₃)(m₄−m) above its chord, which gives the asserted bound there too.

Let U=V+Vᵀ be the undirected support and Q=1−U its complement. Write ρ=2m, d(x)=∫U(x,y), t₃=∫U(x,y)U(y,z)U(z,x), and w=∫Q(z,x)Q(z,y)(1−Q(x,y)). Counting common neighbors on each support edge gives the exact identity
```
t₃−(2ρ²−ρ) = 2 Var(d) + w.
```
Also 6h−t₃ is nonnegative: it accounts for open directed two-step paths with coefficient six and cyclic support triangles with coefficient two. At m₃ and m₄, 8m²−2m=(11/3)m−1. The derivative of their difference in m has absolute value at most 6 on [0,1/2]. It follows that 6h−(2ρ²−ρ)≤ 6D+72 sqrt(D). Thus, with β=80η⁸, each of w, Var(d), and 6h−t₃ is at most β. In particular the complement degree is within 9η⁴+24η⁸ of 1/K in L¹, for the nearer K.

### Elementary quantitative clustering

For each pivot x let b(x) count bad complement wedges in which x is the middle, plus twice the count in which x is one specified endpoint, integrated over the other two labels. Its integral is 3w. Discard pivots with b(x)>sqrt(β); their measure is at most 3 sqrt(β), so all incident edits cost at most 6 sqrt(β). In the residual label set choose any pivot whose residual Q-neighborhood has measure at least β^(1/4), and make that neighborhood a cluster. Missing edges inside the cluster count bad wedges through the pivot as middle. Present edges from the cluster to the remaining label set count bad wedges through the pivot as endpoint. Both directions together cost at most 3 b(x). Remove the cluster and repeat. At most β^(−1/4) clusters are chosen. The final residual has Q-density mass at most β^(1/4); replace its edges by zeros. This gives a disjoint union of clique squares and a zero residual whose L¹ distance from Q is at most
```
Δ = 4 β^(1/4) + 6 sqrt(β) ≤ 30 η².
```
The degree mass of this union differs from 1/K by at most 40η² in L¹. Thus all clusters with size outside 1/K±η, and the residual, have combined mass at most 40η. There must be exactly K clusters in that interval: K−1 clusters of size at most 1/K+η cannot cover 1−40η, and K+1 of size at least 1/K−η cannot fit. They leave at most Kη uncovered.

### Make the arrows uniform, then undo the packing

On those K clusters only, complete the orientation between clusters and remove arrows within clusters. Denote the result there by Z. The undirected support edits, and the directed kernel edits, each cost at most Δ; complete missing pairs in either direction but never reverse a present cross edge. For the two orientations of an open path or a triangle, a triple's status can change only if one of its three unordered pair statuses changes. Thus each of the probabilities of an open directed two-path and a cyclic triangle on the good clusters is at most β+3Δ≤100η². Open directed two-paths with endpoints in one cluster were counted among those of V because they have no support edge there; after completion the same criterion holds for Z and the comparison uses all three pairs.

Fix two good clusters I,J. Conditional on a label in I, let p be its arrow-out fraction to J. The average of p(1−p) is at most 12500η², since the corresponding directed paths with middle in I and both endpoints in J have weight |I| |J|²≥(1/5)³. Likewise for columns. The row-majority and column-majority predictions each have error at most 25000η² in the normalized rectangle, using min(p,1−p)≤2p(1−p). Their disagreement is at most 50000η². Since row and column choices are independent under sampling the rectangle, the minority among row majorities has mass at most that disagreement. The entire rectangle is therefore within 75000η² in normalized distance of one direction. The majority directions cannot form a cyclic triple of clusters: a sampled triple in those classes has Lebesgue weight at least 1/125 and agrees with those three directions with conditional probability at least 1−225000η², which exceeds the cyclic error budget. Hence the directions form a total order. The cross-rectangle repairs in total cost at most 75000η². Edges incident to uncovered labels cost at most 8η; balancing class sizes costs at most a further 8η after assigning the uncovered labels and moving at most Kη of excess mass. The resulting canonical ordered kernel C, possibly under a non-rank partition, satisfies ∥V−C∥₁≤30η.

The row masses A of F differ from the row masses of C by at most 31η in L¹. Sorting the latter cannot increase this distance to the sorted A (the quantile coupling minimizes mean absolute difference; equivalently use layer cake on all threshold sets). Thus ∥F−F_K∥₁=∥A−A_K∥₁≤31η for the canonical **rank** kernel F_K. Finally apply Euclid's row-fill penalty: each wrong cell in any row costs at least 1/(2K) against the cut halfway between allowed and forbidden column weights of F_K (or below the minimum weight for a zero row). For the original W the total penalty is at most h(W)−h(F)+3∥A−A_K∥₁, by row-mass preservation for W−F and the bound on changed weights. Hence
```
∥W−F_K∥₁ ≤ 2K ( D + 93η ) < 900η.
```

## 2. Quantitative transfer of the shared moment

Write e=28/43, m*=15/43, δ=10^(−104), ε=e−δ. Suppose every finite nested diagram of the cited source-fan family has an ε-coverage law. Use its compactness and joint increasing-index Ramsey reduction, preserving all the named edge constraints. In both the outer ordinary cone and the ordinary tail of a fixed inner cone, the Kallenberg representation gives a random kernel. Its means satisfy E m≤m*+δ and E(2m−h)≥e−δ. The supporting inequality therefore gives |E m−m*|≤δ and E D≤(43/18)δ.

Take η=6·10^(−7). By Markov the bad seed probability P(D>η^16) is less than 8.5·10^(−5). Replace each ordinary kernel by its close canonical ranked kernel from the lemma, and bad seeds by any canonical kernel. Choose the closer of the two by L¹ distance in the rank chart to make this choice measurable. The mean L¹ perturbation is at most α=1/1600, by 900η+(43/18)δ/η^16<1/1600. If desired, in each representation couple an original and a replacement comparison with a common uniform for that pair, conditional on seed and tags. One spoke bit disagrees in mean probability at most α. The replacement's probability of K=3 differs from 27/43 by at most 24(δ+α), because its two omission masses 1/3 and 3/8 differ by 1/24.

In the **outer** cone, a link can only be kept when at least one endpoint spoke is omitted. The probability of this allowed event is E(2m−h)≤(25/18)(m*+δ)+1/6=e+(25/18)δ. It differs from actual retention by at most (43/18)δ. For both shared links the canonical replacement changes the allowed joint event by at most 3α (three involved spokes). The shift in mixing proportions costs at most 24(δ+α). Using the exact source-fan moment from the cited construction, the actual joint retention J thus obeys
```
J ≥ 547/1032 − 27α − 29δ.
```

In the **inner** cone leave the arbitrary special unary spoke law unchanged. Conditional on its common seed let a be the probability that a special spoke is omitted, and g=E[Y(1−b(T))] where Y is that omission bit and b(T) is the outgoing ordinary omission mass for its label. The link between special and ordinary has allowed probability E m+E g, so E g≥13/43−2δ, and E a≤m*+δ. Replacing only the ordinary kernel changes E g by at most α, with no assumption on how Y depends on the tags. For each canonical regime the inequality of the cited source-fan proof is (1−a)²≤1+a/3−2g_replacement. The actual two special spokes are independent conditional on the seed, not necessarily independent of the ordinary labels. Consequently
```
J = E(1−a)² ≤ 22/43 + 2α + (13/3)δ.
```
The two bounds contradict one another: 19/1032>29α+34δ. This proves the finite obstruction at ε and the advertised upper bound. Independence was introduced only by the joint subsequence representation, not assumed for the original Darby selection law. Separate marked chart rigidity is not assumed: the ordinary tail can be quantized while the special unary law remains completely arbitrary.

## Exact arithmetic receipt for the chosen parameters
```js
const den=10n**8n,eta=60n,deltaDen=10n**104n,aDen=1600n;
const n=900n*eta*18n*deltaDen*eta**16n+43n*den**17n;
const d=18n*deltaDen*eta**16n*den;
if(n*aDen>=d || 29n*1032n*deltaDen+34n*1032n*aDen>=19n*aDen*deltaDen)
  throw Error("parameter margin");
```
This checks the final rational margins, not the clustering or ordinal statements.