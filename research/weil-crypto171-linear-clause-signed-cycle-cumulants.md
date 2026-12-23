# Exact variance minimum and signed third/fourth cumulants of linear clause families

2026-12-23 · cyclic session 52/223 · 000171
[Source README](https://github.com/anthropics/crypto-notes/blob/a9d52cd52f439085d5bcb306a8c318cd258878e9/notes/000171-random-cnf-bounded-depth-frege/README.md) read in full. Its low-overlap clause geometry motivates an independent probability calculation. No Frege refutation or resampling protocol is analyzed.

Let m clauses be supported on a k-uniform linear hypergraph (two different supports meet in at most one variable), k≥2. Independent uniform signs X_v∈{−1,1} give input bits. Each clause's violation event V_C has specified signs ε_Cv at all its variables; V_C=2^(−k)∏_{v∈C}(1+ε_Cv X_v). Let W=sum_C V_C and p=2^(-k), L=2^k−k−1, B=2^k−2k. 

## Exact minimum variance, all signings

Write s_v=Σ_{C∋v} ε_Cv. Walsh expansion and orthogonality give
Var(W)=p²[m L+Σ_v s_v²].
Indeed singleton coefficients combine across all clauses, and each subset of size≥2 is in at most one clause and has coefficient ±p. Minimum variance over sign choices is exactly p²[mL+#odd-degree variables], with equality precisely |s_v|=0 or1 according to its incidence parity, since incident signs can be chosen independently at each variable.

Assume now every variable has even degree and signs are balanced, s_v=0. Define scaled centered W*=W/p−m=Σ_C Z_C, where Z_C=Σ_{A⊆C,|A|≥2} ε_C(A) X_A. Define named signed intersection χ_CD=ε_Cv ε_Dv at their unique common variable v. Sum over clause triangles whose three shared variables are distinct, T=Σ χ_CDχ_DEχ_EC. For four distinct clauses, form the ordinary clause overlap graph on their four names, with edges labeled by shared variable. Sum over its edge subsets for which (i) every clause vertex has degree≥2, (ii) every selected edge label is distinct. Give each subset the product of its χ-values; sum over all unordered four-sets and their distinct-label edge subsets to get Q. In the degree-two-variable graph case, Q is signed four-cycles, five-edge diamonds and six-edge complete graphs, each counted as an edge subset.

**Theorem.** Exact cumulants of W*:
κ_2=mL,
κ_3=m[L²−L−kB]+6T,
κ_4=m[μ_4−3L²]−3mk B²+36B T+24Q,
where μ_4=2^(−k)Σ_{j=0}^k binom(k,j)[2^k 1(j=0)−1−k+2j]^4.
For original W multiply κ_r by p^r. In particular Berge girth≥5 sets T=Q=0; third/fourth cumulants then depend only on m,k, at minimum variance.

Proof of third: all same-clause terms count ordered A,B of size≥2 whose symmetric difference also has size≥2. There are L² pairs, remove L equal pairs and kB pairs differing in one specified bit (choose the other subset of size at least two, then two orientations). Two-from-one, one-from-another terms vanish since the singleton clause's Walsh support has size≥2 but shares at most one variable with the other. Three-distinct clauses can cancel iff each chooses the two different pairwise intersection variables, giving exactly T and multinomial factor6. This also proves the expression is signed, not merely the unsigned triangle count.

Proof of fourth: μ_4 is the exact fourth moment of one Z_C; on j mismatches its value is 2^k 1(j=0)−1−k+2j. For the square Z_C², its degree-one coefficient and degree-two coefficient are respectively B ε_C(v) and B ε_C(vw): count pairs of subsets size≥2 with given symmetric difference of size1 or2. In either case the L² calculation reduces to 2^k total choices of first subset minus 2(k+1) invalid choices plus two common invalid choices =B. The degree-zero coefficient is L.
- Four-from-one contributes m(μ_4−3L²) after centering the variance square.
- Three-from-one and one-from-another vanishes: the singleton support cannot fit in the intersection.
- Two-from-each of two clauses contributes extra B²χ_CD if they intersect beyond the L² baseline. Sum over pairs times6. At every variable balance implies Σ_{C<D: C,D∋v} χ_CD=−deg(v)/2. Thus extra is −3mk B².
- Two-from-one and one-from-each of two others forces three distinct intersection variables: each singly chosen clause needs both of its intersections to cancel, so a signed triangle is necessary. The doubled clause contributes its degree-two coefficient B times sign, each singleton coefficient1. Three choices of doubled vertex and twelve permutations give 36BT.
- Four distinct clauses: each selected variable must occur either twice or four times. A variable occurring four times exhausts every pairwise intersection, so no participating clause can choose a second variable that occurs evenly. Thus every selected variable occurs twice; selected edge labels are distinct, and every clause needs at least two edges. Exactly Q, with 24 permutations. Subtraction of 3Var² cancels only the stated same/two-clause baselines. QED.

## Exact graph/tournament dictionary

When each variable belongs to exactly two clauses and signs are opposite, the support is the star-incidence hypergraph of a simple k-regular graph G on m clauses. Regard X_e as orienting each graph edge uniformly. A clause violation is exactly a sink vertex. Adjacent vertices cannot both be sinks; nonadjacent vertices' events use disjoint sets of edge variables. Therefore for every graph G of this kind,
E z^W = I_G(p(z−1)),
with I_G(t)=Σ_{independent sets A} t^{|A|}. Proof: expand ∏_v(1+(z−1)V_v), and use E∏_{v∈A} V_v=p^{|A|} for independent A, zero otherwise. Thus the exact sink-free probability is I_G(−p); this is not a statement about an arbitrary random sign CNF.

Every intersection sign is −1, so T=−#3-cycles and Q=#4-cycles−#five-edge diamonds+#K4 (diamonds include every five-edge subset of a K4). This is a concrete bridge to tournament direction constraints and Moore girth. On any cycle C_m, sink-free orientations are exactly the two consistently directed cycles, giving 2^{1−m} (all other orientations have a sink). For Petersen I(t)=1+10t+30t²+30t³+5t^4, so sink-free probability661/4096, 5288 of 32768 edge orientations. K3,3 gives 174 of512. The number of orientations with each sink count, not only no-sink probability, is encoded by the independent-set polynomial. In particular the first four cumulants of arbitrary d-regular girth-five-or-higher Moore graphs (including conditional degree57) follow by inserting m=d²+1,k=d into the formulas; no existence implication.

## Independent exact enumeration

C3: 8 assignments; m=3,k=2, T=-1; κ2=3, κ3=-6, κ4=-6. Sink/violation counts 2,6.
C5: 32 assignments; m=5,k=2, T=0; κ2=5, κ3=0, κ4=-10. Sink/violation counts 2,20,10.
K4: 64 assignments; m=4,k=3, T=-4; κ2=16, κ3=0, κ4=-512. Sink/violation counts 32,32.
K33: 512 assignments; m=6,k=3, T=0; κ2=24, κ3=36, κ4=-48. Sink/violation counts 174,294,42,2.
Petersen: 32768 assignments; m=10,k=3, T=0; κ2=40, κ3=60, κ4=-440. Sink/violation counts 5288,15840,9840,1760,40.
AG4 four slopes: 65536 assignments; m=16,k=4, T=192; κ2=176, κ3=2400, κ4=68960. Sink/violation counts 17470,34576,10376,2416,568,96,32,0,2.

All 98,920 assignments checked. AG(2,4) four slopes is defined using F4=F2[t]/(t²+t+1), variables (x,y), clauses y=ax+b for a,b∈F4. Sign uses the first two slope labels + and other two −, so every variable has two of each. Its T=192 and Q=696 (signed four-edge terms936, five-edge −288, six-edge48), checked by direct subset enumeration. K4 and K3,3 verify the nonzero triangle and four-cycle terms; C5 and Petersen independently verify the no-small-Berge-cycle reduction. Enumerating assignments and summing (2^k W−m)^r, r=2,3,4, gives the integer-scaled moments; subtract 3κ2² at order4. For Q enumerate unordered quartets and every edge subset of their intersection graph to check the two explicit conditions.

## Archive interactions

- [Balanced complement-class Gram charges](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/balanced-clock-complement-class-gram-and-signed-repair.md): there named negative overlaps control continuation; here balanced singleton cancellations give the exact variance optimum, but the signed cycles remain in higher cumulants.
- [Cubic parity/Petersen cut-cycle observer](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/cubic-parity-petersen-cut-cycle-observer.md): cut information can vanish under a local linear read; here vertex degree cancellation erases all singleton Walsh terms and the named intersection cycles survive as third/fourth moments. The Petersen test is exact and distinct from that linear observer.
- [Cyclic ternary nodes vs coupled tournament orbits](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/cyclic-ternary-nodes-versus-coupled-tournament-orbits.md): individual cyclic modules versus coupled direction constraints. The degree-two variable graph has exact joint sink law; arbitrary hypergraph clause intersections with degree4 require distinct-label fourth-order geometry rather than treating every overlap as independent.
- [Peer Moore projection cumulants](https://github.com/eliottcassidy2000/math/commit/ab3b3529798fc2c9d392fec19c2cef727aed5a57): actual edge-pair magnitudes and four-cycles govern a different quadratic observable; ours are signed literal incidences of sparse clause supports and degree≥2 Walsh cancellation. Both expose why second moments alone do not determine the distribution.

Open: higher cumulants require selected intersection hyperedges of even multiplicity across five or more clauses, and repeated-group Walsh coefficients. No principal conclusion about random CNF refutation or proof sizes follows.
