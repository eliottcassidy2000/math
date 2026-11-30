# The two sides of a Paley deletion and the fifteen matchings inside one code

**PROVED.** For a doubly regular tournament, the adjacency characteristic polynomial of a set determines that of its complement. Its integer Hamilton descent polynomial can be recovered from the histograms of the smaller cards. Reversing a matching in a Paley tournament gives a different, exactly additive polynomial invariant in Golay coordinates. At 23 vertices any three disjoint reversals give a cube of binary code dimensions, and all fifteen matchings on the same six vertices give exactly the same final code.

**FINITE-EXACT.** For six consecutive vertices the fifteen matchings give eleven distinct Hamilton path counts. At width eleven, over the ternary code, the three matchings on four consecutive vertices give three distinct counts. These distinguish labeled arc information lost by the code.

We inherit the [cyclic knot coordinates and code identifications](../frozen_flow_torus_knots_prime_codes_20261130/README.md), the [two Paley projections and the orthogonal-trade counterexample](../paley_automata_orientation_trades_20261129/README.md), and the [distinction between seven-wise contact statistics and physical integer gains](../../../session212/cycle-spectrum/PORTS-AND-GOLAY.md). Below the same arc edit is retained in both the code and the integer Hamilton count. For the adjacency convention and the classical one- and two-deletion formulas see [Boussaïri, Souktani, Talbaoui and Zouagui](https://arxiv.org/abs/2112.05460).

## The complementary card is a polynomial reflection

Let the doubly regular tournament have order $n=4k+3=2a+1$, where $a=2k+1$ is the common outdegree and each pair has $k$ common outneighbors. Let $A$ have row-to-column arcs. For a set $S$ of $s$ vertices put $P_S(x)=\det(xI-A[S])$, $P_\emptyset=1$, $P_S^*(x)=(-1)^sP_S(-1-x)$, and $D=x^2+x+k+1$. Then

\[
 P_{\bar S}(x)=D^{a-s}\big((x-k)P_S^*(x)-(k+1)P_S(x)\big).
\]

This holds in the rational function field for every $s$, and gives a polynomial identity with nonnegative exponents as written for $s\le a$. It follows from $A+A^t=J-I$, $AA^t=(k+1)I+kJ$, and $AJ=JA=aJ$. They imply $A^2+A+(k+1)I=(k+1)J$. On the zero-sum space the two conjugate roots of $D$ have the same multiplicity, so $P_V=(x-a)D^a$. Multiplication now gives
\[
 (xI-A)^{-1}=\frac{(x+1)I+A}{D}+\frac{k+1}{(x-a)D}J .
\]
Jacobi's complementary minor identity computes $P_{\bar S}$ as $P_V$ times the $S$-principal minor of this inverse. Put $M=(x+1)I+A[S]$. Then $\det M=P_S^*$, $\det(M-J)=P_S$ by transposition, and $\det(M+tJ)=\det M+t(\det M-\det(M-J))$. Substitution proves the claim.

There are two different ways to simplify the formula.

* The fixed point of the two histories $x\mapsto-1-x$ is $x=-1/2$. Substitution gives the odd integer identity
  \[
   \det(I+2A[\bar S])=n^{a-s+[s\text{ even}]}\det(I+2A[S]).
  \]
  Thus all prime factors away from $n$ survive with exactly the same valuations. For $s\le a$ and positive exponent the radical on the larger side is precisely the radical of $n\det(I+2A[S])$, up to sign. The identity supplies a fixed-point specialization with a prescribed prime support.
* In characteristic $\ell\mid k+1$ the unreflected term vanishes everywhere. The complementary polynomial reduces to $[x(x+1)]^{a-s}(x+1)P_S^*(x)$ for $s\le a$. This happens in the binary width-23 and ternary width-11 Golay coordinates. At width 11 over the binary field, $k=2$, $D=x^2+x+1$ and both terms remain. This adjacency quadratic and the cyclic shift of order eleven are different operators. For the latter it is $2^5=-1\bmod 11$ that sends a primitive eigenvalue to its inverse and produces the separate degree-ten to degree-five descent.

## A half deck determines the Hamilton descent polynomial

For a linear ordering of all vertices, mark each adjacent step going against the tournament. Let $L_T(z)$ count these orderings by number of marks. Its constant term counts ordinary directed Hamilton paths. For **any** induced tournament $U$ with adjacency $B$ and polynomial $P$, the rational function for sums of directed walk counts is
\[
 Q(y)=\mathbf1^t(yI-B)^{-1}\mathbf1=P^*(y)/P(y)-1 .
\]
Indeed $yI-B+J=(y+1)I+B^t$, so this follows from the rank-one determinant identity. Give a forward step weight 1 and a backward step weight $z$. The resulting matrix is $B_z=B+zB^t=(1-z)B+zJ-zI$, and its walk resolvent is
\[
 \mathbf1^t(xI-B_z)^{-1}\mathbf1
 =\frac{Q(y)}{1-z-zQ(y)},\qquad y=\frac{x+z}{1-z}.
\]
This identity holds over rational functions. Its expansion at infinity has polynomial coefficients in $z$. Inclusion-exclusion over vertex subsets gives
\[
 L_T(z)=[x^{-n}]\sum_{S\subseteq V}(-1)^{n-|S|}\mathbf1^t(xI-(A[S])_z)^{-1}\mathbf1.
\]
Indeed, the coefficient counts walks with $n$ vertices counted with repetition. Requiring full support forces all visits distinct. For a doubly regular tournament, pair $S$ with its complement and apply the reflection formula above. Consequently the **unlabeled histogram** of $P_S$ at every size $s\le (n-1)/2$ suffices for every coefficient of $L_T(z)$. The rational functions use the multiplicities of the individual polynomials at each size.

Write $h_0,h_1$ for the constant and linear coefficients. In every arc-transitive tournament, reversing one arc changes the path count by
\[
 \frac{h_1-(n-1)h_0}{\binom n2}.
\]
Across all possible arcs, every Hamilton path is lost at its $n-1$ used arcs and every ordering with exactly one backward step is gained at its unique marked arc. Transitivity makes all losses and gains uniform. The affine square multipliers and translations give arc transitivity in the Paley examples.

|Order|$h_0$|$h_1$|Hamilton paths after any single reversal|
|---:|---:|---:|---:|
|7|189|504|159|
|11|95,095|635,360|89,357|
|23|15,760,206,976,379,349|290,862,452,689,954,200|15,539,408,159,026,023|

These finite values use the endpoint recursion in [CODE-count.cpp](CODE-count.cpp). Translation identifies the last vertex with zero after each deletion. The small coefficient pair supplies the integer one-arc change without enumerating flipped tournaments.

## What a matching adds to a Golay row code

Let $A$ be the cyclic Paley adjacency for $(n,\ell)=(23,2)$ or $(11,3)$. Write $e(r)=(r,-\sum r_i)$ across the original $n$ cyclic labels and one check label $\infty$. The code $G$ spanned by $e(\mathrm{row}_i A)$ is the corresponding extended Golay code of minimum distance $d=8,6$, respectively. Indeed the unextended row space contains the constant line since $a\ne0\bmod\ell$, and the zero-sum part is one old projector image. Transposition replaces it by the other projected code, permuted by $i\mapsto-i$. Both punctured codes therefore have distance at least $d-1$. [Projectors, code spans and weight enumerators](../frozen_flow_torus_knots_prime_codes_20261130/README.md).

For any set of physical arc flips whose endpoints lie in $U$, $|U|\le d-2$, let $F=A_{\rm new}-A$ in characteristic $\ell$. Then
\[
     G_{\rm new}=G\oplus e(\operatorname{rowspan} F).
\]
Suppose the untouched rows fail to span $G$. Before extension one can choose a column vector $v$ annihilating all untouched rows and detecting an omitted row. Then $Av\ne0$ is supported on $U$. This contradicts the distance of the column code. Therefore we may subtract the original touched rows from their new versions. The added differences live on $U\cup\{\infty\}$ of size at most $d-1$, so their intersection with $G$ is zero. For a matching, every edge contributes an invertible two-by-two alternating block to $F$, and its row space is the full space on its endpoints. The added vectors are precisely the zero-sum vectors supported there and at $\infty$.

In particular any binary three-edge matching on six vertices gives code dimensions $12,14,16,18$ by cube level, independent of the order of flips. Over the ternary field two disjoint edges give $6,8,10$. At binary width 23 all **fifteen** perfect matchings of the same six endpoints give the identical final 18-dimensional code, leaving fifteen possibilities for the physical wiring.

### When the resulting weight-two words reach an eighth coordinate

Fix six binary endpoints and let $B=U\cup\{\infty\}$. The weight-two words in the top code are edges of one of two graphs, after omitting isolated coordinates.
\[
   K_8\quad\text{or}\quad K_7\ \sqcup\ K_2 .
\]
The first occurs on precisely $1/57$ of the choices of $U$, the second on $56/57$. This denominator comes from a seven-coordinate incidence calculation.

The 759 weight-eight words (octads) have pairwise intersections of size at most four by the distance bound. Since $759\binom85=\binom{24}5$, every five-set is on exactly one octad. For a seven-set $B$, at most one octad meets it in at least six vertices, because two such intersections share at least five. Counting shows every seven-set has one. The seven-sets with overlap seven and six number respectively $759\cdot8$ and $759\binom86\cdot16$. Their sum is $\binom{24}7$. In the enlarged code a pair is either supported in $B$, or differs from a word of the old code by an even subset of $B$. Such a nonzero old word must have weight eight since its weight is even, at most nine, and at least eight. When the unique octad contains $B$, its eighth vertex joins all seven vertices of $B$. When it meets $B$ in six vertices its two outside points form the unique extra pair. Exactly 253 octads contain the specified parity coordinate by the five-set property. Hence exactly $253\cdot7=1,771$ of the $\binom{23}6=100,947$ possible $U$'s give $K_8$.

### Distinct path counts in one row code

In the Paley orientation $i\to j$ iff $j-i$ is a nonzero square, take $U=\{0,1,2,3,4,5\}$. The associated graph is $K_7\sqcup K_2$. The fifteen matchings have eleven different Hamilton counts from **15,095,460,796,478,097** to **15,122,500,582,788,601**. Two coincide exactly when they agree up to the reflection $i\mapsto 5-i$. This involution reverses all Paley arcs, so it preserves Hamilton counts by reversing the paths. Seven matchings are fixed and the rest give four two-element orbits. The converse on this six-set follows from the complete fifteen-entry computation. At ternary width eleven the matchings $01|23,02|13,03|12$ on the chosen four points give **84,107**, **83,271**, **83,391** paths, although all three give the same ten-dimensional row code. In particular the additive cube in code dimensions does not transport its gains to the integer count for Chan–Pak. Degree-57 Moore graph existence remains open.

Run `python3 -B CODE-check.py` for independent lower-half card identities at 7 and 11 and the 23-site weight-two graph. The compile and run commands at the heads of [CODE-count.cpp](CODE-count.cpp) and [CODE-matchings.cpp](CODE-matchings.cpp) reproduce all the integer counts. The latter uses under 0.8 GB of path tables.
