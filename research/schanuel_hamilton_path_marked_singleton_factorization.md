# A Hamilton-path period test with an exact factorization theorem

For a finite tournament \(T\), give each directed arc its own variable and define
\[
P_T(X)=\sum_{P\text{ directed Hamilton path}}\prod_{e\in P}X_e .
\]
At \(X=1\) this is the Chan–Pak count. Keeping the independently marked variables exposes a genuine decomposition theorem: the irreducible factors of \(P_T\) come exactly from cutting the ordered strong-component chain at each interior singleton component. The singleton belongs to both pieces incident to the cut, and no arc variable is shared between those pieces. A piece with no arcs contributes 1. In particular every strong tournament of order at least three has an irreducible Hamilton-path polynomial over \(\mathbb Q\) (indeed over any field).

## Strong component: one marked cycle suffices

Choose a directed Hamilton cycle, which exists in a strong tournament, and set all variables outside it to zero. The resulting polynomial is
\[
\sum_{i=1}^n \prod_{j\ne i}X_j .
\]
It is irreducible: a factorization of a multiaffine polynomial puts each variable in at most one factor, and in a nontrivial such partition a variable from each factor can independently be omitted in a product of selected monomials. The displayed support never omits two variables. This contradiction works in any characteristic because disjoint variable sets cannot create cancellation between different product monomials. The original polynomial is homogeneous, so a factorization into positive-degree homogeneous factors would specialize to a factorization of the same positive degrees: no factor can vanish since the product does not, or turn into a nonzero constant. Hence the original is irreducible.

## General orders: exactly singleton cuts

The strong components are ordered, with all cross arcs pointing forward. A Hamilton path visits them in this order using one boundary arc between neighbors and one spanning path in each component. An interior singleton \(v\) therefore factors the polynomial into the path polynomial on the left ending at \(v\) and the one on the right starting at \(v\). These are just the induced-piece path polynomials because \(v\) is a sink for the left and source for the right.

To prove there are no other factors, work on one piece without an interior singleton. If it has more than one component, specialize each nonsingleton component to the edges of a chosen directed Hamilton cycle, retaining all boundary arc variables. The paths are now indexed by the omitted cycle edge of each nontrivial component; its tail is the path end and its head the path start. In each boundary every available contact occurs for some choice, and distinct contacts at that boundary never co-occur. Each internal cycle edge is incompatible with the boundary contacts that choose it as omitted through either incident boundary. Thus all variables of the specialized polynomial are in one connected incompatibility graph: boundaries are joined through every intervening nontrivial component, and internal cycle variables attach to an incident boundary. For the two-singleton piece the single arc is already irreducible. In a multiaffine factorization, incompatible variables cannot be in different factors (choose a monomial containing each and multiply); connectedness proves irreducibility. Lift it back by homogeneity as above.

## Where the logarithmic input matters

Mark the arc variables by distinct positive prime logarithms \(X_e=\log p_e\), in a common finite variable register. These are linearly independent over \(\mathbb Q\) by prime factorization. **Using Schanuel's inequality as an input**, they are algebraically independent, because their exponentials are algebraic. Consequently one equality between products of these scalar readings certifies an exact polynomial identity. Unique factorization and the theorem above recover the multiset of marked pieces with no interior singleton from such a multiplicative equality. In particular a strong marked board cannot masquerade as a product of two nonconstant marked boards in this logarithmic reading. This is a positive use of the transcendence input: it makes a single prescribed logarithmic observation faithful to the marked algebra, rather than merely ruling out a proposed numerical identity.

The same structural certificate can be made unconditional with a different, larger observation: choose distinct powers of a base using a binary-place exponent per arc, and choose the base larger than the largest coefficient of the polynomials being compared, so no carry occurs. Neither observation recovers irreducibility after setting all variables to 1. A strong tournament can have composite Hamilton count, and a \(7p\) target cannot be obtained by formally multiplying by an independent seven-path factor. The desired division by seven must use actual shared contacts or another permitted specialization. This theorem distinguishes the marked algebra from the numerical selector; it does not establish universal coverage.

For the absolute comparison analogy, the separating period tests the rational polynomial object. It does not produce integral Frobenius transport or a height bound. The relevant next test is whether a Frobenius-compatible comparison can retain these named seam variables until the selected integral specialization, rather than asking a generic period equality to produce the specialization.