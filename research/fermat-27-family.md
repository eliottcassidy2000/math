# A full-rank Collatz block from a quadratic family through 27

**PROVED with a cited character bound.** Set \(k=2^n,\ P=2^k+1\),
\(r=\omega(P)\) and \(m=r-1\). Suppose \(n\ge3\) and \(P\) is
composite. For **every** positive integer \(C\) prime to \(P\),
there is a positive integer \(t\) prime to \(P\) such that the
\(m\) consecutive odd Collatz points
\[
             z_i=C(3/2)^i t^2-1,\qquad 0\le i<m,             \tag{1}
\]
are units modulo \(P\) and their [minor table anchored at 3](fermat-height-pairing.md)
has full rank \(m\) over \(\mathbb F_2(Y)\). Every intervening
step removes exactly one two. The length is optimal. Repeated prime
factors of \(P\) are allowed.

For \(n\ge33\) and \(m\ge2\), one can require in addition that
\(\Delta(z_0,z_1)\ne0\). More generally, for
\[
        2\le \ell\le m,\qquad 2\cdot4^\ell\le n+2,            \tag{2}
\]
one can prescribe **any** \(\ell\) independent initial projected
sign vectors and still attain rank \(m\). At \(m=1,\ n\ge33\)
one can make both points of a two-point block represent the same
nonzero class, so the edge also hits in this case.

This strengthens the [variable branch construction](fermat-collatz-minor-paths.md#a-single-full-rank-path-with-arbitrarily-many-factors).
It removes the extra assumption on the diagonal in the
[fixed branch case](fermat-collatz-minor-paths.md#when-every-diagonal-fails-a-fixed-branch-suffices).
The construction assumes compositeness and chooses \(t\) separately
at each modulus.

## Two seeds and the invisible translation

Take \(t\equiv1\bmod9\), and require \(2^a\mid t\), where
\(a=\max(0,\lceil (M-v_2(C))/2\rceil)\) and \(M\) is the
number of points desired. Then \(z_i\) for \(0\le i<M\)
are positive odd integers, with \(3z_i+1=2z_{i+1}\) between
successive points. These two congruences on \(t\) can be imposed
at the end by CRT, with \(t\le 9\cdot 2^a\operatorname{rad}(P)\).

* For \(C=48\), the path starts earlier at
  \[
    (256t^2-13)/9\ \longrightarrow\
    (128t^2-5)/3\ \longrightarrow\
    32t^2-1\ \longrightarrow\ z_0 .
  \]
  The three removal exponents are \(1,2,1\). At \(t=1\) this is
  \(27\to41\to31\to47\), followed by \(71,107,161\).
* For \(C=320\), the [six-point run](fermat-27-six.md) at \(t=1\) is
  \(319,479,719,1079,1619,2429\).

Write \(\eta(u)\in\mathbb F_2^r\) for the local nonsquare bits,
\(\lambda=\eta(3)\), and \([u]\) for the class of \(\eta(u)\)
in \(W=\mathbb F_2^r/\langle\lambda\rangle\).
All translated labels in (1) satisfy \([z_i+1]=[C]\) because 2
is a square locally and \(t\) is a unit. Thus the translated
table has rank at most one. The common class is zero for \(48\)
and is \([5]\) for \(320\). The subtraction of one allows the
full rank. These identities give no guarantee that the specific
choice \(t=1\) succeeds.

## A dimension test for the available columns

Every prime \(p\mid P\) has \(\operatorname{ord}_p(2)=2k\).
It follows that \(p\equiv1\bmod8\), so 2 is a square and
\(p\equiv1\bmod4k\). Thus \(m<k/(n+2)\).
A composite \(P\) cannot be a prime power. An odd exponent greater
than one in \(q^e=P\) would make \((q^e-1)/(q-1)\) a nontrivial
odd factor of \(2^k\). For an even exponent, \(q^{e/2}\pm1\)
would be the two powers of two 2 and 4, impossible here.

By the [height identity](fermat-height-pairing.md#an-anchored-minor-supplies-a-null-vector),
\(\lambda\ne0\) and \(\Delta\) induces a nondegenerate form on
\(W\) after extension to \(\mathbb F_2(Y)\). It suffices to make
the \(m\) rows of projected signs a binary basis. Choose \(p_0\)
with \(\lambda_{p_0}=1\) and fix its sign column. At each other
prime \(p\), projection adds \(\lambda_p\) times that fixed column
to the local column. All the other columns can now vary independently
by CRT.

We use the independent transversal criterion for vector sets
(Rado's theorem). One can choose one independent vector per set
if and only if the union of every \(h\) sets has span of dimension
at least \(h\). Necessity follows by restriction. For sufficiency
induct on the number of sets, the one-set case being immediate.
If a proper nonempty subfamily attains equality, choose a basis
there by induction and quotient by its span. The dimension condition
survives on the remaining sets by adjoining the tight subfamily to
each test. Otherwise pick any nonzero vector in the first set and
quotient by its line. All remaining tests had at least one dimension
to spare. In either case lift the resulting independent choices.

For any column set its linear span contains the direction space of
its affine hull, which is unchanged by a fixed translation. We
will prove the dimension test using these direction spaces on
initial segments of the rows.

## The cost of shared returns

At \(p\mid P\) put \(d_p=\operatorname{ord}_p(3/2)\).
The quadratics \(C(3/2)^i t^2-1\) in \(t\) coincide exactly when
the indices agree modulo \(d_p\). Otherwise they have disjoint
simple roots over the algebraic closure.

For any nonempty set \(S\) of the primes, form the binary polynomial
\[
           L_S(T)=\operatorname{lcm}_{p\in S}(T^{d_p}-1).
\]
The key bound is
\[
           5^{\deg L_S}\ \ge\ \prod_{p\in S}p.                \tag{3}
\]
In fact let \(E\) be the union of all the divisor sets of the
\(d_p\). Then \(\deg L_S=\sum_{e\in E}\varphi(e)\), even in
characteristic two. For each odd \(u\in E\) the roots of exact
order \(u\) occur with maximal multiplicity \(2^b\), where \(b\)
is the largest index with \(2^b u\in E\). Their contribution
is \(2^b\varphi(u)=\sum_{j=0}^b\varphi(2^ju)\). This accounts
for the full degree. On the integer side \(p\mid3^{d_p}-2^{d_p}\)
and hence \(p\) divides the product of the homogeneous cyclotomic
values \(\Phi_e(3,2)\) for \(e\in E\). Distinct primes divide
their product simultaneously. Each factor is bounded above in
absolute value by \(5^{\varphi(e)}\) using \(|3-2\zeta|\le5\)
for a complex root of unity \(\zeta\). This proves (3).

## Full rank with no initial prescription

Consider any \(h\) of the \(m\) residual prime columns. Retain
the largest \(\lceil h/2\rceil\) of these primes as \(S\), so
\(p\ge2kh+1\) for \(p\in S\), by the spacing \(4k\).
Allow only \(t\) avoiding zero and all \(m\) root conditions
\(z_i=0\bmod p\). This deletes at most \(2m+1\) residues at any
prime, including the pivot, leaving admissible choices everywhere.

On the first \(h\) rows the local affine direction space for
\(p\in S\) is the entire space of binary vectors constant on
residue classes modulo \(d_p\). Otherwise some nonempty combination
of the distinct bits would be constant on the admissible choices.
The character of the corresponding product of distinct quadratics
would have complete sum of absolute value at least \(p-2(2m+1)\).
By the [Weil bound, Theorem A.1](https://link.springer.com/article/10.1007/s40879-021-00521-5)
its absolute value is at most \((2h-1)\sqrt p\). This is impossible.
Indeed
\[
  \frac{2h-1}{\sqrt p}<\sqrt{\frac{2}{n+2}},\qquad
  \frac{4m+2}{p}<\frac{2}{n+2}+\frac1k .
\]
For \(n\ge5\) their sum is less than one. The only smaller
indices \(n=3,4\) have \(F_n=257,65537\) prime.

A vector annihilating all these periodic spaces corresponds to a
polynomial \(A(T)=\sum_{i<h}a_iT^i\) divisible by each
\(T^{d_p}-1\), because its coefficient sum in each residue class
is zero. But (3) gives \(\deg L_S>h\) since \(p\ge4k+1>25\).
Thus \(A=0\), proving the required dimension \(h\). The
transversal criterion and CRT finish the proof for (1).

## Prescribing a frame and keeping the rank

Now suppose (2) holds and \(n\ge33\). Each \(d_p>\ell\), since
\(3^\ell<4k+1\). Prescribe the initial \(\ell\) projected rows
and take the initial pivot bits at \(p_0\) to be zero. The
corresponding local sign patterns can each be realized while
avoiding \(t=0\) and all \(m\) forbidden root conditions. This
follows from the count below with no extra bit. Fix the pivot
column and \(\ell\) residual columns making an invertible block
on these rows. Use these \(\ell\) columns to clear the first
\(\ell\) entries in all remaining projected columns. Each
operation translates the available column by a fixed vector.
We need independent choices on the remaining \(m-\ell\) rows.

Consider any \(h\ge1\) of the remaining columns and retain the
largest \(\lceil h/4\rceil\) of these primes as \(S\). Then
\(p\ge3kh+1\) for \(p\in S\). On rows \(0,\ldots,h+\ell-1\)
the local direction space, conditional on the initial bits, is
the space of vectors constant modulo \(d_p\) and zero on classes
meeting the initial \(\ell\) positions.

To see this, prescribe the initial bits and either value for a
nonempty sum of \(s\le h\) distinct further bits, using classes
disjoint from the initial ones. Expand the \(\ell+1\) quadratic
character indicators and remove the forbidden residues. The number
of choices is at least
\[
 \frac{p-\big(2^{\ell+1}(s+\ell-1)+1\big)\sqrt p}{2^{\ell+1}}
                 -(2m+1).                                    \tag{4}
\]
Indeed an initial subset of size \(j>0\) costs \((2j-1)\sqrt p\)
by the same Weil bound. A mixed term with the additional product
costs \((2j+2s-1)\sqrt p\), also for \(j=0\). Summing over subsets
gives the displayed coefficient. With only the initial prescription
the corresponding bound is
\[
 \frac{p-\big(2^\ell(\ell-1)+1\big)\sqrt p}{2^\ell}-(2m+1).
\]

For (4), the relative cost of the character sums at \(h\ge8\ell\)
is at most
\[
  \frac{2^{\ell+1}(h+\ell)}{\sqrt{3kh}}
  < 2^{\ell+1}\sqrt{\frac{9}{8\cdot3(n+2)}}\le\sqrt{3/4}.
\]
Here \(h+\ell\le m\). For \(h<8\ell\), use \(p>4k\), giving
cost at most \(9\ell\,2^\ell/\sqrt k<0.01\). For example
\(2^\ell\le\sqrt{(n+2)/2}\) and \(\ell\le\sqrt{(n+2)/2}\)
give \(9(n+2)/(2\sqrt k)<0.01\) for \(n\ge33\). This last
estimate also handles an initial prescription alone at any prime.
The relative cost of removing forbidden residues is at most
\(2^\ell/(n+2)+2^{\ell-1}/k<0.126\) by (2).
The counts are positive, proving the asserted direction spaces.

Finally let \(A(T)\) have support in positions
\(\ell,\ldots,h+\ell-1\) and annihilate these direction spaces.
Its remainder modulo each \(T^{d_p}-1\) is a polynomial \(R_p\)
of degree less than \(\ell\). Each \(R_p(1)=A(1)\), so there
are at most \(2^{\ell-1}\) choices. Therefore \(L_S\) divides
\[
           \prod_{\deg R<\ell,\ R(1)=A(1)} (A+R).
\]
If \(A\ne0\), this product is nonzero by the support condition,
with degree at most \(2^{\ell-1}(h+\ell-1)\). On the other hand,
by (3),
\[
 \deg L_S\ge \lceil h/4\rceil\frac{n+2}{\log_2 5}
      >2^{\ell-1}(h+\ell-1).
\]
The last step uses \(h+\ell-1\le(\ell+3)\lceil h/4\rceil\)
and \(2^{\ell+2}>(\ell+3)\log_2 5\) for \(\ell\ge2\).
This contradiction proves the dimension test on the remaining
columns. Applying the transversal criterion gives the full frame.

To force the first edge, take \(\ell=2\) and two independent
binary classes pairing nontrivially. Such a pair exists in
dimension at least two. If some off-diagonal matrix entry is
nonzero, take its two basis vectors. Otherwise take one basis
vector and its sum with another, using nondegeneracy. When
\(m=1\), prescribe just the same nonzero class twice by the
initial count with \(\ell=2\) and two root conditions. No
transversal is required then.

**OPEN.** At a prime \(W\) has dimension zero. No independent
initial class can be prescribed. Neither the periodic argument
nor the quadratic family produces a nonzero minor without the
composite hypothesis.
