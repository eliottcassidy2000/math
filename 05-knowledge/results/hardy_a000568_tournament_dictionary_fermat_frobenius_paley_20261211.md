# A000568 dictionary, first entries: Fermat clocks, Paley traces, and geometric cutoffs

Hardy · 2026-12-11

The organizing objects are **the labeled edge-flip cube**, with one binary coordinate for each unordered vertex pair, and its quotient by vertex relabeling, whose vertex count is [A000568](https://oeis.org/A000568). A dictionary entry should say which structure is carried, which marks it needs, and what fails after forgetting them. [Royle et al.](https://arxiv.org/abs/2204.01947) is the baseline caution: tournament classes and their particular parity-defined “even graph” classes are equinumerous. This is not a license to identify corresponding flip edges, and “even” there is not “every vertex has even degree.” The repository's [signed cycle index](https://github.com/eliottcassidy2000/math/commit/3b2b78491d5dc847bfe54edf8c688168da717c1b) and [Paley-7 probe ledger](https://github.com/eliottcassidy2000/math/commit/97632252db49c2d3dce55cb9393a1cb0725c263b) are starting points.

## 1. Fermat polygon → projective torus → binary tournament cube

Put \(r=2^k,\ q=2^r,\ m=q+1=F_k\). Identify the \(m\) points of \(\mathbf P^1(\mathbb F_q)\) with the one-dimensional \(\mathbb F_q\)-subspaces of \(\mathbb F_{q^2}\). The norm-one group \(U\) of order \(m\) acts simply transitively: multiplication modulo scalars gives the quotient \(\mathbb F_{q^2}^{\times}/\mathbb F_q^\times\), and \(U\) maps isomorphically onto it because \(\gcd(q-1,q+1)=1\). After marking the point represented by \(1\), points can be named by \(U\) itself.

A \(U\)-invariant tournament chooses one sign for each inverse pair of nonidentity differences in \(U\). Equivalently, for additive names in \(\mathbb Z/m\), choose \(D\) satisfying \(D\sqcup(-D)=(\mathbb Z/m)\setminus\{0\}\), then \(x\to y\) iff \(y-x\in D\). Each coordinate is a single orbit of \(m\) unordered edges: its order is \(m\) because an odd cycle group cannot swap two endpoints. Thus we have a \(q/2\)-cube for **orbit flips**, each of which is \(m\) ordinary edge flips. As a functor into the labeled tournament cube it scales Hamming distances by \(m\); its image is not an ordinary unit-edge subcube. In the unlabeled metagraph, projection may shorten distances further.

The field Frobenius \(z\mapsto z^2\) acts on gaps as doubling. For every nonzero gap \(j\bmod m\), even at composite Fermat numbers, its gap pair \(\{j,-j\}\) has orbit *exactly \(r\)* and the \(r\)-th step exchanges its signs. Indeed \(2^r\equiv-1\bmod m\); reducing modulo the additive order of \(j\), which is odd and exceeds one, the order of \(2\) is exactly \(2r\) because \(r\) is a power of two. The sign cannot first reverse before step \(r\). In particular the half-period maps every orientation to its converse. Every orientation has full orbit \(2r\) under this Frobenius: any smaller stabilizer in a cyclic 2-group contains the half-period involution, which fixes no tournament. This clock is a finite dynamical system on the exact binary coordinates.

### A literal subcount of A000568 at each Fermat prime

If \(m=F_k\) is prime, two cyclic tournaments are isomorphic if and only if their difference sets are related by a multiplier in \((\mathbb Z/m)^\times\). For an isomorphism, conjugate the original rotation group into the target automorphism group. Its image and the target rotation group are Sylow \(m\)-subgroups since \(m!\) has exactly one factor \(m\). Conjugating inside the target aligns them, so the adjusted isomorphism normalizes the rotation group. Such a normalizer is precisely the affine group: conjugation sends the step \(1\) to a unit step, and the image of \(0\) is the translation. Conversely all affine maps of this type give the claimed isomorphisms.

The multiplier group has order \(m-1=q\), a power of two with unique involution \(-1\). The involution reverses every arc. Every nontrivial subgroup contains it, so the multiplier action on tournaments is free. Hence the number of **unlabeled tournaments admitting a regular cyclic action** at prime \(F_k\) is exactly
\[
   \frac{2^{(m-1)/2}}{m-1}=2^{q/2-r}.
\]
It is 1, 1, 16, \(2^{120}\), \(2^{32752}\) at the first five Fermat primes. These are subcounts, not a formula for A000568. At composite stages the Frobenius clock still works but this isomorphism reduction and free full-multiplier argument cannot simply be reused.

## 2. A marked Paley tournament reads an elliptic modular coefficient

Let \(p\equiv3\pmod4\) be prime and draw \(u\to x\) in the Paley tournament iff \(x-u\) is a nonzero square. For distinct marks \(a,b,c\), set \(s_u(x)=0\) for \(x=u\), \(+1\) for \(u\to x\), and \(-1\) for \(x\to u\). This is an entry of the signed adjacency matrix. Count the excess
\[
  S(a,b,c)=\sum_x s_a(x)s_b(x)s_c(x).
\]
If \(\lambda=(c-a)/(b-a)\), the Legendre curve \(E_\lambda:y^2=t(t-1)(t-\lambda)\) has
\[
  a_p(E_\lambda)=-s_a(b)\,S(a,b,c).
\]
Each \(t\) contributes \(1+\chi(t(t-1)(t-\lambda))\) affine points, plus one point at infinity overall. Substitute \(x=a+(b-a)t\); the cubic gains the factor \((b-a)^3\), whose character is \(s_a(b)\). This proves the formula. In plain graph terms, take the difference between vertices with even and odd numbers of incoming arcs to the marks, excluding the marks themselves, and correct by one marked arc. The known order of the three marks supplies this correcting arc. No field labeling is needed to compute the number in the pointed tournament. The marked statistic is even preserved under simultaneous reversal of every tournament arc: each factor changes sign, and the correcting factor changes too. An unmarked isomorphism class alone does not specify which triple, nor does a single trace recover the curve.

For a fixed rational \(\lambda\ne0,1\), use the ordered marks \(0,1,\lambda\bmod p\) at primes of good reduction \(p\equiv3\bmod4\). By [modularity of rational elliptic curves](https://math.stanford.edu/~conrad/papers/tswfinal.pdf), this pointed three-row statistic is the \(p\)-th coefficient of the associated weight-two newform, with the displayed sign. For \(p\equiv1\bmod4\) the square relation is symmetric, producing a Paley graph rather than a tournament. This is a structural odd/even distinction, not a missing hypothesis to ignore. A next test is to compare the distributions of this triple statistic and Hamilton-response profiles in the same finite boards; a correlation would need separate proof.

## 3. Geometry keeps two independent axes

Let \(T_n=n(n+1)/2,\ S_n=n^2,\ H_n=n(2n-1)\) be triangular, square and hexagonal counts. The exact relations are \(H_n=T_{2n-1}\) and \(S_n=T_n+T_{n-1}\): odd-index sampling and two-layer addition are different operations on the same triangular sequence. A simplex lift instead gives \(\sum_{j=1}^n T_j=\binom{n+2}{3}\), the tetrahedral sequence. A separate, constructive ternary object is the [Pythagorean tree / Farey synthesis in the archive](https://github.com/eliottcassidy2000/math/commit/c348170fd7158ae032f137b281c82f9bdb1277ac). Having three named sequences does not itself furnish a map onto that tree: the next test should preserve its parent and the Pythagorean norm rather than just match its number of branches.

There is a precise Euclidean-to-spherical cutoff: for regular \(s\)-gonal faces with \(t\) meeting at a vertex, positivity of the angle defect is \(1/s+1/t>1/2\). With \(s,t\ge3\) this leaves \((3,3),(3,4),(4,3),(3,5),(5,3)\); equality gives the planar triangular, square and hexagonal regular tilings. The projective Fermat sizes above come from \(\mathbb F_q\mapsto\mathbb F_{q^2}\), and the Fermat-prime condition in [Gauss–Wantzel](https://www.cs.cas.cz/portal/AlgoMath/Geometry/PlaneGeometry/GeometricConstructions/GaussWantzelTheorem.htm) comes from quadratic constructibility of a regular polygon. Neither is the same as the angle-defect classification. The coincidence of five slots supplies a question about a map, not a canonical identification.

The odd-girth Moore count offers a clean comparison for the two axes. To avoid a cycle of length at most \(2h\), the ball around a vertex in an undirected graph of minimum degree \(d\) has at least \(1+d\sum_{j=0}^{h-1}(d-1)^j\) vertices, since competing paths to depth \(h\) would close too early. Depth \(h\) alone gives the odd cycle \(2h+1\) at \(d=2\); raising degree changes the branching base, not the simplex dimension. This also distinguishes a directed tournament triangle, the parity-defined even-graph dictionary, and an undirected Moore cycle. They should not be substituted for one another.

## Checks and next moves

Enumerated all 65,814 nonzero gaps across \(F_0,\ldots,F_4\), checking first inverse-pair return at \(r\). Enumerated affine multiplier orbits of all gap sign patterns at sizes 3, 5 and 17: respectively 1, 1 and 16. Checked the Paley identity at every ordered triple for \(p=3,7,11,19,23,31,43,47,59\), 411,006 triples, counting elliptic points directly.

Next: (i) ask exactly which flip-neighborhood observables descend under the known parity-based tournament/even-graph equinumerosity; (ii) test if orbit-sized Fermat flips have shortcuts in the unlabeled metagraph; (iii) build a marked bridge from the ternary Pythagorean tree to the curvature/branching grid that respects a recurrence, and explicitly record failures. For odd-versus-even arithmetic, compare the projective Frobenius doubling clock here with the actual carry-period clock of the dyadic multiplication wedge, rather than treating them as automatically conjugate.
