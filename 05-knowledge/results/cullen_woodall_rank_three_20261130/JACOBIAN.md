# An exact rank-four field and a rank exponent in one integer graph

**PROVED** for the squarefree positive twists and labeled graph observable defined below. **CITED** inputs are rational elliptic 2-descent, the canonical height theorem, Monsky's matrix, and Gao's reconstruction of Alpöge's map. **FINITE-EXACT** covers the four points and graph witnesses, and two finite-prefix enumerations. The height asymptotic is for each fixed twist.

## 1. The three-sheeted fiber and its lost sign

In dimension three the characteristic-zero Jacobian conjecture has a counterexample of generic degree three, and adjoining identity coordinates gives examples in every dimension at least three. Dimension two remains **OPEN**. Both the identity and the counterexample have differential rank three at every point in dimension three. The tangent sweep has multiple global inverse branches, and some branches escape to infinity above its exceptional locus. See [Gao, §3.4](https://arxiv.org/html/2608.00222v2#S3.SS4), [THM-1300, explicit three-dimensional Keller map](../../../01-canon/theorems/THM-1300-jacobian-counterexample-dixmier-A3-explicit.md), and [THM-1330, Keller monoid and nonproperness](../../../01-canon/theorems/THM-1330-keller-monoid-exact-picture-inverse-jelonek-cusp-rule.md). [MISTAKE-237, nilpotent-matrix rank versus Keller collisions](../../../01-canon/MISTAKES.md) records the failed inference from the existence of a nilpotent matrix to a polynomial collision.

For a nonsingular elliptic curve \(E:y^2=u^3+Au+B\), the target \((Y,X,1)\), with \(X=A+4/3\) and \(Y=A/3+4/27-B/2\), has fiber isomorphic over the coefficient field of characteristic zero to \(E[2]\setminus\{O\}\). Indeed, translating the tangency polynomial \(w^3-2w^2+Xw-2Y\) by \(w=u+2/3\) gives the Weierstrass cubic. Each simple root reconstructs precisely one source point. This inherited identification includes the Galois action. [Prior fiber formulas and rank certificates, §§1–2](../cullen_woodall_keller_torsion_rank_20261130/README.md)

**Twist obstruction at all levels.** On \(E^{(d)}:y^2=u^3+d^2Au+d^3B\), the isomorphism over \(\mathbf Q(\sqrt d)\) is \((u,y)\mapsto(du,d\sqrt d\,y)\). Conjugating the square root changes this identification by negation. Its quotient by negation, \(u\mapsto du\), is already defined over \(\mathbf Q\) and commutes with every multiplication map on the quotient lines. It identifies every torsion level modulo simultaneous sign, with its Galois action and all transition maps. Even the whole compatible system of these unsigned maps cannot recover the rational rank. The rational points of the quotient line retain the untested condition that the Weierstrass right-hand side be a rational square to lift to a rational elliptic point. This is the missing arithmetic condition in the graph construction below.

## 2. The first biquadratic example has rank exactly four

At Cullen–Woodall index four the neighboring values are \(65,63\). Their squareclasses generate \(K=\mathbf Q(\sqrt{65},\sqrt7)\), with nontrivial characters \(7,65,455\). Put \(E_d:y^2=x^3-d^2x\). The rational character projectors on \(E_1(K)\otimes\mathbf Q\) identify its rank with the sum of the four rational twist ranks. The inherited independent points give ranks at least \(1,2,1\) on the three nontrivial twists. On the middle twist the two Kummer classes remain independent modulo rational torsion. [Prior character decomposition, point checks and independence proof](../cullen_woodall_keller_torsion_rank_20261130/README.md)

The pure 2-Selmer dimensions from Monsky’s matrices are 0, 1, 2 and 1 for the twists 1, 7, 65 and 455 respectively. These upper bounds meet the exhibited independent points on every twist. The companion [square-sum rank calculation](SQUARES.md) records the calculation and an independent PARI/GP replay. [Watkins, Donnelly, Elkies, Fisher, Granville and Rogers, §4.1](https://www.dpmms.cam.ac.uk/~taf1000/papers/rankcongr.pdf)

Thus \(\operatorname{rank}E_1(K)=4\) unconditionally. The three-point Keller fiber already splits over \(\mathbf Q\), where \(E_1\) has rank zero. On each of the three rational twists in the table, the equality of rank with pure 2-Selmer dimension also gives \(\Sha(E_d/\mathbf Q)[2]=0\) by the Kummer exact sequence. This last conclusion concerns the rational twists individually.

## 3. Rank as an exponent in the square-sum graph

In the graph on \(1,\ldots,H\) join distinct positive integer labels when their sum is square. For positive squarefree \(d\) let \(N_d(H)\) count increasing triples of neighbors of vertex 1 of the form
\[
 (4a^2-1,4b^2-1,4c^2-1),\quad
 b^2-a^2=c^2-b^2=dL^2,\quad a,b,c,L>0,\quad \gcd(a,b,c,L)=1 .
\]
Each triple determines \(L\). The primitive condition removes graph copies obtained by rescaling the square roots. The inherited [AP-anchor common-neighbor theorem](../ap_triangle_common_neighbors_20261019.md) determines existence after dilation and gives arbitrarily many neighbors for every congruent gap. Here the count retains height and removes that dilation multiplicity.

Let \(r=\operatorname{rank}E_d(\mathbf Q)\). For \(r=0\) the count is identically zero. For \(r>0\),
\[
 N_d(H)\sim \frac{\operatorname{vol}(B_r)}
 {2\,8^{r/2}\sqrt{\det G_d}}(\log H)^{r/2}.
\]
Here \(B_r\) is the Euclidean unit ball, \(G_d\) is the Gram matrix on a free Mordell–Weil basis in the convention \(\hat h(P)=v^\mathsf{T}G_d v\), and \(\hat h\) is normalized by \(2\hat h(P)=h(x(P))+O_d(1)\). The graph height \(H\) bounds the largest vertex label.

**Proof.** A triple determines \(X=b^2/L^2\) and the point \(Q=(X,abc/L^3)\) on \(E_d\), up to negation when its sign is forgotten. Each of \(X-d,X,X+d\) is a rational square. The rational halving criterion for split Weierstrass cubics gives \(Q\in2E_d(\mathbf Q)\). Conversely every nonzero \(Q\) in this subgroup has all three coordinates \(x(Q)-d,x(Q),x(Q)+d\) rational squares. The rational torsion of this congruent-number curve consists exactly of its 2-torsion, so none of these squares vanish. Clearing the three positive roots' least common denominator recovers the unique primitive quadruple. Indeed a common divisor of all four entries would reduce the denominator, and a prime dividing \(b\) and \(L\) would also divide \(a\) and \(c\). Thus \(\gcd(b,L)=1\). This is a bijection with the nonzero doubled group modulo negation. [Halbeisen and Hungerbühler, halving formulae](https://people.math.ethz.ch/~halorenz/publications/pdf/div2.pdf), [Congruent square-gap classes, torsion proof](../congruent_square_gap_classes_20261019.md)

Since \(b^2>dL^2\) and \(d\ge1\), the logarithmic height of \(X\) is \(\log b^2\). The largest pin \(4c^2-1\) lies between \(b^2\) and \(8b^2\), uniformly. Write \(Q=2P\). The group \(2E_d(\mathbf Q)\) is identified by doubling with \(E_d(\mathbf Q)/E_d[2](\mathbf Q)\), once per free lattice vector. The logarithm of the largest pin is \(2\hat h(2P)+O_d(1)=8\hat h(P)+O_d(1)\). Counting vectors in the corresponding expanding ellipsoids gives the stated main term. Removing zero costs one vector and dividing by two identifies the two signs. The bounded height error gives the same leading constant by squeezing. [Silverman, *The Arithmetic of Elliptic Curves*, VIII.9](https://www.math.ens.psl.eu/~obenoist/refs/Silverman.pdf)

In particular the exponents for the three Cullen–Woodall character classes are \(1/2,1,1/2\). The product \(N_7(H)N_{65}(H)N_{455}(H)\) grows as a positive constant times \((\log H)^2\), half the rank four in the exponent. This counts three independently chosen labeled triples in one graph prefix. A single unweighted motif count, with its twist or height forgotten, need not separate the rational ranks.

## 4. Marked certificates

For a nontorsion \(P=(x,y)\), three square roots for \(x(2P)-d,x(2P),x(2P)+d\), up to their signs, have common denominator \(2y\) and numerators \(x^2-2dx-d^2, x^2+d^2, x^2+2dx-d^2\), respectively. Applying the formula to the independent points gives actual positive integer graph vertices via the triple of §3.

| \(d\) | \(P\) | \((a,b,c,L)\) |
|---:|---|---|
| 7 | \((25,120)\) | \((113,337,463,120)\) |
| 65 | \((-25,300)\) | \((7,97,137,12)\) |
| 65 | \((-16,252)\) | \((1889,4481,6049,504)\) |
| 455 | \((-441,2352)\) | \((3967,4097,4223,48)\) |

The two witnesses at \(d=65\) carry independent rational directions because of their marked preimages and the cited descent. Membership in the same graph family alone does not certify independence. For the hostile control \(H=10^6\), the pure-rank-one class 455 still has zero examples, while the counts for \(1,7,65\) are \(0,1,1\). Both enumeration by the two outer neighbors and enumeration by the square denominator give these results.

Replay from the repository root with `python3 05-knowledge/results/cullen_woodall_rank_three_20261130/jacobian_check.py`. This checks the four graph marks by both duplication and direct equations. Independently, PARI/GP's `ellrank(ellinit([0,0,0,-d^2,0]))` gives lower and upper bounds equal to \(0,1,2,1\) respectively. None of these steps use BSD or GRH.

## 5. A Gauss disk measured by products of integer vertex labels

Fix the exhibited infinite-order point \(P=(25,120)\) on \(E_7\). For every positive integer \(n\) let \(V_n\) be the largest pin of the primitive triple attached to \(2nP\) in §3. Different positive multiples give different triples, because equality would imply \(2mP=\pm2nP\). Give every triple its two possible signs and adjoin a formal zero with label \(V_0=1\). Write \(V_{-n}=V_n\). This construction marks the cyclic subgroup generated by the given point and needs no generator certification.

Set \(c_P=8\hat h(P)>0\). If the signed integer index is measured using the canonical height, then \(\hat h(2nP)/(4\hat h(P))=n^2\). Thus ordered signed pairs with sum of these normalized heights at most \(R^2\) count exactly the lattice points of the Gauss disk. A comparison almost as precise holds with the measured integer graph labels themselves. Define
\[
 A_P(R)=\#\{(m,n)\in\mathbf Z^2:V_mV_n\le e^{c_P R^2}\},\qquad
 L(R)=\#\{(m,n)\in\mathbf Z^2:m^2+n^2\le R^2\}.
\]
Then for every \(\epsilon>0\),
\[
                     A_P(R)=L(R)+O_{P,\epsilon}((1+R)^\epsilon).
\]

**Proof.** By §3, \(\log V_n=c_P n^2+O_P(1)\) uniformly over all signed indices. A pair counted by exactly one cutoff therefore has \(m^2+n^2\) in an interval of fixed length centered on \(R^2\). It meets only a bounded number of integers \(k\). For \(k>0\) each such circle contains at most \(4\tau(k)\) lattice points by the two-squares formula. The elementary divisor bound \(\tau(k)=O_\delta(k^\delta)\), applied with \(\delta=\epsilon/2\), gives the assertion. For this bound, factors \(a+1\) from primes \(p\ge 2^{1/\delta}\) satisfy \(a+1\le p^{\delta a}\), and each of the finitely many smaller primes contributes a bounded extra factor. [Hirschhorn, *Arithmetic Consequences of Jacobi’s Two-Squares Theorem*](https://web.maths.unsw.edu.au/~mikeh/webpapers/paper68.pdf)

In particular \(A_P(R)-\pi R^2\) retains signed excursions of the usual circle error at every positive power scale. A new bound on one discrepancy in that range transfers to the other. The normalizer \(c_P\), the marked cyclic subgroup, both signs, ordered pairs and the product cutoff are part of the construction. Counting arbitrary triples or dropping the axis contributions changes the observable.
