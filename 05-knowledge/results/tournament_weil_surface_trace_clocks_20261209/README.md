# A tournament Weil surface with an exact extension-field return

There are three distinct tests: a coordinate skeleton at q=1; a pairing on two copies of a relational object; and a compiler that outputs actual permitted moves. These are finite models, not a construction of Spec Z over F_1 or a proof of RH or P=NP.

## 1. The finite Grassmann skeleton keeps its frame

Mark a Hamilton path as an ordered basis on n tournament vertices. A k-subset of positions p_1<...<p_k indexes a Schubert cell of the Grassmannian over F_q: take rightmost echelon pivots at those positions. Its unrestricted positions in row i are the earlier nonpivot columns, totaling p_i-i. The point polynomial is the sum over subsets of q^(sum_i(p_i-i)). At q=1 every pivot set contributes one. At q=2 use an ordered source and target copy of the frame. Each free position is a comparison from a pivot on the source copy to a nonpivot on the target copy, so the marked paths within each copy stay intact. Fix the other comparisons. This is a family of *marked comparison boards*, not the claim that all subspaces are unmarked tournament classes. The symmetric group permutes coordinate subsets, and changing the order of the marked frame really is a basis permutation upstairs. Not all cell data transfers through the q=1 skeleton.

An economical profile retains some of the lost degrees without storing whole frames. For an ensemble of labelled Hamilton paths P of one tournament, set
\[
 F_S(t)=\sum_P e^{t(\sum_{v\in S}R_v(P)-k(k+1)/2)},
\]
with R_v the rank of v. After normalization, the first and second log derivatives at zero of the singleton and pair profiles recover the mean ranks and full rank covariance matrix. In particular twice the cross covariance is the pair variance minus the singleton variances. This gives a legitimate second-moment invariant, not an entire path deck. The comparison surface below does not depend on a choice of Hamilton path.

## 2. The Paley surface: interior pairing and square-root scale

Let q be an odd prime power congruent to 3 mod 4. On V=F_q put S_ab=χ(b-a), with χ the quadratic character extended by zero. Its signs orient the Paley tournament. Write J for the all-ones matrix and P=I-J/q. The doubled-incidence correspondence K=J+S has 2 for an arc, 0 for the reverse, and 1 on the diagonal. This is a positive integral relation, not a permutation. Its row and column sums are q.

The axis removal on V×V is M↦PMP. On the resulting primitive matrices take the intersection pairing to be minus the real Frobenius inner product; sign reversed it is positive definite. The diagonal is I before removing the axes, P afterwards. From the elementary quadratic-character identities S1=0, S^T=-S, SS^T=qI-J,
\[
 \mathrm{tr}(K^m)-q^m=\langle P,PK^mP\rangle_F,\qquad
 \|PK^mP\|_F^2=(q-1)q^m.
\]
In particular the error is bounded by (q-1)q^(m/2), just as the curve proof pairs the primitive diagonal with a Frobenius graph. In fact S^2=-qP, so the error is zero at odd m and (q-1)(-q)^(m/2) at even m. These are genuine counts of weighted closed walks with a specified starting site. They are not counts of rational points on an algebraic curve. The primitive determinant is (1+qu²)^((q-1)/2), with its reciprocal roots on the square-root circle.

The two-point content of the norm goes beyond nonnegative inner products. In any regular tournament of odd order q, if S is its orientation matrix and c(a,b) counts shared out-neighbors of different vertices, then
\[
 (SS^T-(qI-J))_{ab}=4(c(a,b)-(q-3)/4), \quad a\ne b.
\]
The diagonal defect is zero. This follows because regularity makes the common out- and in-neighbor counts equal for any pair. Thus the square-root spectral circle for K on the primitive space is equivalent to zero row-pair defect. It is not automatic: real skew symmetry makes S normal, but does not make every singular value sqrt(q). It also explains why q≡1 mod 4 cannot have an odd-order tournament with this exact circle.

## 3. Exact descent from every extension, including the even degrees

Let Q=q^m, W=F_Q, and T:W→V be the field trace. On the upstairs sites define the positive integral correspondence
\[
 K^{[m]}=J_Q+(-1)^{m-1}S_Q,\qquad (S_Q)_{xy}=\chi_Q(y-x).
\]
If m is odd it is a doubled tournament; if m is even it is the doubled adjacency of a symmetric graph with one identity loop per site. The even complement sign is essential. Identify a function f on V with its pullback f∘T upstairs. Then **exactly**
\[
 K^{[m]}(f\circ T)=(K^m f)\circ T.
\]
Thus the m-fold recurrence at the small board is physically realized as the quotient of an explicit larger comparison matrix, not just matched to a spectral bound.

Proof: field trace is onto. Constants have eigenvalue Q on both sides. Take a nontrivial additive character ψ on V. For a≠0 the base character ψ(ax) has S eigenvalue χ(a)G_q, with \(G_q=\sum_u\chi(u)\psi(u)\), and upstairs ψ(aT(x)) has eigenvalue χ_Q(a)G_Q. Since χ_Q(a)=χ(a)^m and \(G_Q=(-1)^{m-1}G_q^m\), the signs cancel. Here the Gauss identity has a short direct proof. Rewrite G_Q as \(\sum_x\psi(T(x^2))\); in a V-basis β_i this quadratic form has nonsingular matrix \(B_{ij}=T(\beta_i\beta_j)\). Diagonalizing it gives \(\chi(\det B)G_q^m\). If M is the matrix whose row j is \((\beta_i^{q^j})_i\), then B=M^T M. Raising det M to q cyclically permutes the m rows and multiplies det M by \((-1)^{m-1}\); hence the quadratic character of det B is that sign. The same character calculation gives \(G_q^2=-q\) (or use \(SS^T=qP\)). All identities hold in arbitrary odd prime-power base, including when the extension degree is a multiple of the characteristic. For nested extensions the corrections compose, since
\[
 (-1)^{mr-1}=(-1)^{r-1}\bigl((-1)^{m-1}\bigr)^r.
\]
This also says exactly what must be retained across layers: the parity of the extension cannot be replaced by an unmarked undirected comparison table.

With U the isometric pullback (divide by the square root of the fiber size), \(U^*K^{[m]}U=K^m\). It is an integer block quotient: for **every** x of trace a, sum the row entries over all y of trace b to get \((K^m)_{ab}\). In particular the diagonal can be read directly from these fiber incidences.

## 4. The boundary sees the return, but not all positivity

The compressed matrix is a finite boundary datum. Write \(B=P_QMP_Q\) and \(B_0=U^*BU\). The decomposition
\[
 \|B\|_F^2=\|B_0\|_F^2+\|B-UB_0U^*\|_F^2
\]
is exact because block averaging is orthogonal projection. The real matrix \(UB_0U^*\) uniquely minimizes the energy for its boundary, without discrete arc constraints. In the field example, the interior term is exactly \(Q(Q-q)\), separating the q-1 visible primitive modes from the Q-q invisible ones. This finite identity is the counterpart used here of fixing boundary data and comparing a renormalized quantity, not a scalar-curvature theorem. In particular positivity of this comparison alone does not force the upstairs square-root spectrum. [The phase and moves note](PHASE_AND_MOVES.md) proves this by a physical 27-site counterexample and gives actual boundary-preserving repair moves.

## Sources and scope

The motivating models are [Borger's λ-ring geometry](https://maths-people.anu.edu.au/~borger/papers/_all/LambdaRingsAndTheFieldWithOneElement.pdf), the diagonal/Frobenius pairing in [the curve proof](https://www2.mathematik.hu-berlin.de/~klingleb/cours/Weil.pdf), and [McCormick's fixed-boundary comparison](https://arxiv.org/abs/2612.12750). They have different objects and positivity hypotheses. The [Hadwiger–Nelson TREE(3) repository](https://github.com/elliotglazer/hadwiger-nelson-tree3/) distinguishes a witness-extraction bridge from a fully supplied formal derivation; the extraction in this packet concerns only the finite comparison problem with its explicit hypotheses. The supplied [PhilPapers link](https://philpapers.org/rec/NIEPND) did not load; only the quoted cube analogy is used. No inference here concerns P versus NP.

The missing arithmetic step is to realize **actual prime or explicit-formula coefficients** in a single compatible positive correspondence system, with the correct norm for all primitive modes. Retaining q=1 pivot counts, fitting a finite set of readouts, or locking a boundary is not that step.

## Worked consequences and replay

[Curve points](CURVE_POINTS.md) gives a point-by-point decoding for (Y^2=X^q-X+t) in every extension, including the symmetric base case. [Phase and moves](PHASE_AND_MOVES.md) connects the fourth closed-walk count to the squared defect and gives triangle and quadrangle repair moves. The [exact replay](replay.js), run as `node replay.js`, checks the quotient for every row, decodes the curve over the relative extension F_729/F_27, and takes the 27-site counterexample to the correct tournament in 39 triangle and 41 quadrangle reversals. Its initial squared defect is 86,400.
