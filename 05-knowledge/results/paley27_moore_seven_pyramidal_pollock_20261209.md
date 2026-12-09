# The Paley 3→27 tower, Moore seven, and the local Pollock boundary

This extends the [Petersen–Paley(11) marking and local cut theorem](f1_reciprocity_petersen_paley_20261130/README.md), the [Moore and Pollock dimension comparison](fermat_bott_simplex_pollock_20261209.md), and the [count-neutral tournament register](collatz_count_neutral_tournament_packets_20261209.md). The new results are an exact Paley arc-link decomposition with an exact repair cost, and a complete classification of the number of polygonal-pyramidal summands needed for **all congruences**. [Executable replay](../../04-computation/paley27_moore_pyramidal_replay_20261209.js).

## 1. The seven completions of one directed arc

Put \(F=\mathbb F_3[\theta]/(\theta^3-\theta-1)\). The polynomial has no root in \(\mathbb F_3\), and Frobenius sends \(\theta\) to \(\theta+1\), giving \(\theta,\theta+1,\theta+2\) in sequence. The norm \(x\mapsto x^{13}\) is the quadratic sign on \(F^\times\). Orient \(x\to y\) when this norm of \(y-x\) is 1. The restriction to every affine \(\mathbb F_3\)-line is a directed 3-cycle: its nonzero differences are a unit multiple of \(1,-1\), with opposite signs. In particular the 27-point tournament is tiled by its 117 distinguished affine-line triangles, one through each pair.

Every arc has exactly \((27+1)/4=7\) cyclic completions. In general the value is \((q+1)/4\) in the Paley tournament for \(q\equiv3\bmod4\). To see it, the affine square multipliers and translations act transitively on arcs, so the number is constant; the number of cyclic triples on \(q\) vertices is \(\binom q3-q\binom{(q-1)/2}{2}=q(q^2-1)/24\), after counting each transitive triple by its source. Divide three times this number by the number of arcs. Thus the 819 cyclic triples of Paley(27) consist of 117 affine ones and 702 others; every arc has one affine closure and six nonaffine closures.

Normalize the arc to \(0\to1\). Its completion set is \(B=\{b:b,\ 1-b\ \text{are nonsquares}\}\). Use the integer address \(a+3b+9c\) for the ternary coefficients of \(a+b\theta+c\theta^2\). A direct field calculation gives
\[
 B=\{2\}\sqcup U\sqcup W,\qquad U=\{10,14,17\},\quad W=\{18,23,26\}.
\]
The singleton is the affine completion. \(U,W\) have traces \(-1,1\), respectively; Frobenius cycles each, and the anti-automorphism \(b\mapsto1-b\) exchanges them and fixes 2. Checking the differences gives \(2\to U\to W\to2\) with each three-set cyclic. So the local tournament is the **blow-up \(C_3[1,C_3,C_3]\)**, not the regular Paley tournament on seven vertices. Its degree multiset is \((2,2,2,3,4,4,4)\). Its directed 3-, 5-, and 7-cycle counts are \(11,27,9\); the only pair of disjoint nontrivial odd cycles is the pair of child triangles. Consequently its ordered-run polynomial from the [odd-cycle expansion](https://arxiv.org/abs/2307.05569) is \(k^7+22k^5+58k^3+18k\), and its Hamiltonian-path count is **99**. This is a count prediction from the seven-vertex link, not a path-count prediction for the whole Paley(27).

There is also an exact projective register. Every nonzero direction in \(\mathbb F_3^3\) has a unique square representative, so the 13 outneighbors of 0 correspond to \(\operatorname{PG}(2,3)\). The columns made from these representatives give the ternary Hamming syndrome rule: every nonzero syndrome determines one position and one sign. Number the representatives by \((\theta^2)^i,\ i\bmod13\). The outneighborhood tournament is circulant with step set \(\{1,3,7,8,9,11\}\); the trace-zero projective line is the Singer difference set \(\{0,7,8,11\}\) (each nonzero ordered difference occurs once). The line and the orientation live on the same directions but are distinct relations.

## 2. The Moore bridge and the three-edge obstruction

In the [Hoffman–Singleton diameter-two identity](https://www.mathpuzzle.com/MAA/29-HoffmanSingleton/Venn%20Diagrams/ibmrd0405H.pdf), \((2A+I)^2= (4d-3)I+4J\). Away from \(d=2\), the nontrivial eigenvalue separation \(t=\sqrt{4d-3}\) must be integral and divide 15. Hence \((d,t)=(3,3),(7,5),(57,15)\) are the candidate pairs, and degree 57 remains a separate existence question. Matching **Moore degree** to **Paley arc-completion number** gives \(q=4d-1=t^2+2\). The resulting arithmetic hosts for \(d=2,3,7,57\) have \(q=7,11,27,227\), respectively (at \(d=2\) the separation is \(\sqrt5\), not an integer). Thus 27 is the only nontrivial member of the odd-degree \(3\)-power tower that matches a possible diameter-two Moore degree. The spectral bridge really is quadratic:
\[
 27=5^2+2=N_{\mathbb Z[\sqrt{-2}]}(-5+\sqrt{-2}),
 \qquad (1+\sqrt{-2})^3=-5+\sqrt{-2}.
\]
This is an integer norm explanation of the square-plus-two match, independent of the finite-field norm that defines the Paley signs. The two operators are not the same: on the centered subspace the Moore operator squares to \(q-2\), whereas the Paley skew operator squares to \(-q\).

There is a literal nesting of the **undirected** graphs: in the pentagon–pentagram model of the [degree-seven Moore graph](https://aeb.win.tue.nl/drg/graphs/Hoffman-Singleton.html), \(P_h(j)\) joins \(Q_i(j+hi)\) over \(\mathbb F_5\). An individual pentagon gives the degree-two 5-cycle; every choice of one \(P_h\) and one \(Q_i\) gives a Petersen graph (steps 1 and 2 with a matching); all ten cycles and all their cross matchings give Hoffman–Singleton. This exhibits 25 Petersen subgraphs without claiming they are all of them. Around one vertex there are 7 spokes and \(7\cdot6\) distinct distance-two sites.

The directed comparison demands a marked seam. If the Paley link \(B\) is used as the tournament on the seven neighbors of a Hoffman–Singleton vertex \(v\), a sharp balanced orientation at \(v\) would require a 3/4 or 4/3 ordinal cut in \(B\); see the [local cut proof](f1_reciprocity_petersen_paley_20261130/README.md). There is no cut because \(B\) is strong. In fact **exactly three complementary-arc reversals** are needed locally. If the outgoing shore has \(r\) vertices of the singleton, \(u\) of \(U\), and \(w\) of \(W\), the number of backwards cross arcs is
\[
 (1-r)u+(3-u)w+(3-w)r+\mathbf1_{0<u<3}+\mathbf1_{0<w<3}.
\]
Minimize over \(r+u+w=3\) or 4: each minimum is 3, attained by taking \(U\), respectively \(\{2\}\cup U\). So the common degree seven does not give compatible orientations for free; the \(1,3,3\) structure predicts the precise local cost. This is a single-star repair cost, not a claim that optimal repairs glue globally on Hoffman–Singleton.

The three regular Euclidean tilings and five Platonic solids are another link test: \(\{p,q\}\) has corner-angle excess \(\pi(1/p+1/q-1/2)\) in its right triangle flag. Zero gives \((3,6),(4,4),(6,3)\); positive gives \((3,3),(3,4),(4,3),(3,5),(5,3)\). On the \(p=3\) slice, \(q=5,6,7\) passes from spherical through flat to hyperbolic. The pentagon axis is shared with the actual graph nesting above. This separates geometric curvature, graph valence, and the number of sides of a flag; degree seven does not force Euclidean or spherical curvature.

## 3. The exact local Waring number between polygons and tetrahedra

Sum successive polygonal layers. For \(m\ge3\), write
\[
 P_m(n)=\sum_{j=1}^{n}\bigl((m-2)\binom j2+j\bigr)
       =T_n+(m-3)T_{n-1}
       =\frac{n(n+1)((m-2)n+5-m)}6,
 \qquad T_n=\binom{n+2}{3}.
\]
This is the ordinary \(m\)-gonal pyramidal number; \(P_3=T_n\). The octahedral stack joins square pyramids of heights \(n,n-1\), giving \(O_n=P_4(n)+P_4(n-1)=T_n+2T_{n-1}+T_{n-2}\). Its successive shell is \(n^2+(n-1)^2\). The cube has \(n^3=T_n+4T_{n-1}+T_{n-2}\). The three axes are actual layer identities, independent of how many such numbers an integer needs.

**Theorem.** Let \(s(m)\) be the least \(s\) such that every residue modulo every positive modulus is a sum of \(s\) values of \(P_m\). Set \(a=m-2\). Then \(s(m)=3\) if at least one of the following holds, and is 2 otherwise:
1. \(m\equiv2\bmod9\);
2. \(m\equiv1,6\bmod7\);
3. \(a\) has a prime divisor \(p\ge7\) with \(p\equiv3\bmod4\).

The values in a congruence can be taken on nonnegative (even arbitrarily large positive) input indices. This is a **local** theorem and distinct from the global assertion that five tetrahedral numbers suffice.

### Proof at 2 and 3

Put \(F(X)=6P_m(X)=aX^3+3X^2+(3-a)X\). At 2, restricting \(X=1+2t\) makes \(F(X)/2\) a polynomial with odd linear coefficient \(F'(1)\) and even higher coefficients. Division by 3 is harmless. Hence one summand suffices at 2 by lifting.

At 3, if \(a\not\equiv0\), the same argument on any chart \(X=r+3t\) works with \(F(X)/3\), since \(F'(r)\equiv-a\not\equiv0\); each chart is bijective on \(\mathbb Z_3\). With \(X=n+1\), the tetra chart is precisely \(6T_n=X^3-X\). Its split residue fiber \(X^3-X=0\) gives the three lifts, while the neighboring Artin–Schreier fiber \(X^3-X=1\) is the irreducible fiber building Paley(27). The same polynomial family therefore supplies both the three local lift charts and the genuine unramified cubic direction; it is not a claim about a global integer bound.

If \(a=3b\), write \(2P_m(X)=b(X^3-X)+X^2+X\). The image mod 3 is \(\{0,1\}\). The residue-zero class has a nonsingular preimage, since the derivatives at \(X=0,2\) are \(1-b,2-b\bmod3\); one is a unit. The only input residue for image 1 is \(X=1\), with derivative \(-b\bmod3\). If \(b\ne0\bmod3\), the two image classes both lift, so two summands suffice. If \(b=0\bmod3\), inputs \(1\bmod3\) always have value \(1\bmod9\), so two summands miss 5 and 8 mod 9. Three suffice: represent target residues \(0,1,2\bmod3\) by reserving respectively zero, one or two copies of \(P_m(1)=1\), one free regular residue-zero input, and padding with \(P_m(0)=0\).

### Proof at primes \(p\ge5\)

Work with \(F=6P_m\) since 6 is a unit. If \(a\ne0\bmod p\), translate and scale to \(x^3+\beta x\) plus a constant, with \(\beta=0\) precisely when \(a^2-3a+3=0\bmod p\).

* If \(\beta\ne0\), count collisions using \(x^2+xy+y^2=-\beta\). The conic has \(N=p-\chi(-3)\) points (complete the square, or count the split/nonsplit norm). If \(r\) critical inputs exist, they give \(r\) two-element fibers, each with a regular second root \(-2x\). The remaining unequal collisions come in groups of six from three-element fibers, so their count is \(N-r=2r+6N_3\). Therefore the image size is \(p-N/3=(2p+\chi(-3))/3>p/2\). Every image has a regular preimage. Two sumsets cover, with a regular input to lift.
* If \(\beta=0\), reduce to sums of cubes. For \(p\equiv2\bmod3\), cubing is a permutation and for every target choose at least one nonzero input. For \(p\equiv1\bmod3,\ p\ge13\), the smooth projective curve \(x^3+y^3=bz^3\) for \(b\ne0\) has at least \(p+1-2\sqrt p>3\) points by Hasse, so there is an affine solution; one input is nonzero. For \(b=0\) use nonzero opposite inputs. At \(p=7\) the cubes are \(\{0,1,-1\}\), whose two-fold sum misses \(3,-3\), while three-fold covers and can always use a nonzero input. The pure-cube condition at 7 is exactly \(a\equiv4,6\bmod7\).
* If \(a=0\bmod p\), the reduction is a nonzero quadratic and its image size is \((p+1)/2\). For sums of two, all targets other than twice the vertex value have a regular representation. Twice the vertex value also does if \(-1\) is square, using opposite square increments. Otherwise both inputs must be vertex inputs, so fixing \(c\equiv-1/2\bmod p\) forces both summands to equal \(F(c)\bmod p^2\). Thus two fail mod \(p^2\). Three suffice: for the exceptional residue first subtract a fixed value \(F(c')\not\equiv0\bmod p\) from the target, then apply the regular pair representation to the remainder. The other residues use a regular pair and a zero.

Hensel lifts all stated regular representations to arbitrary powers. Combine input residues by CRT, reserving the extra prime precision for the denominator 6, and pad with zeros where fewer slots suffice. A prime \(p\ge5\) not dividing \(a(a^2-3a+3)\) always exists; its image has fewer than \(p\) values, so \(s(m)\ge2\) universally. This proves the classification.

### The seven-direction consequence

For \(m=6\), the hexagonal pyramid values modulo 7 are exactly \(\{0,1,4\}\); two summands miss 3 and 6 and three cover. For \(m=3,4,5\), two suffice modulo every modulus; the ordinary octahedral polynomial also needs only two locally (as proved in the [earlier local theorem](fermat_bott_simplex_pollock_20261209.md)). Thus on the family interpolating from triangular layers to hexagonal ones, **seven genuinely detects a new obstruction**. It does not fix the global thresholds five and seven in Pollock’s conjectures; for tetrahedra all congruences already pass with two. A promising global transfer must therefore preserve positivity and height, not just the projective direction or the residue class. The finite replay checks 580 pairs of shape and modulus as a separate check on the formulas.

For the point bound used above see [Hasse's elliptic-curve bound as proved in Silverman's notes](https://www.math.brown.edu/johsilve/Presentations/WyomingEllipticCurve.pdf), or use the standard Hasse–Weil bound for smooth plane cubics.
