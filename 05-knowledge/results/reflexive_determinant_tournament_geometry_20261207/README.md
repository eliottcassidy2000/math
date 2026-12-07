# Reflexive determinants and transitive routing

Source anchors: [binary square and two framed tilings](../binary_clock_paley_mahler_20261207/README.md), [marked midpoint Schur determinant](../magic_square_marked_splice_20261206/SPLICE.md), [the Pfaffian boundary](../pfaffian_pentagon_boundary_20261129/BOUNDARY.md), and [THM-1950's Hamiltonian determinant comparison](../../../01-canon/theorems/THM-1950-h-ge-disc-reduced-to-strongly-connected.md). No external novelty claim is made for the classical algebra.

## 1. Reflexivity fills idle sites. Transitivity forbids returns.

Write A for the ordinary loopless adjacency matrix and B=I+A for its reflexive completion. In the Leibniz expansion of det B, a permutation is a cover by directed cycles, with fixed points represented by the diagonal 1's. A cycle of length r contributes sign (−1)^(r−1); unused vertices have weight 1. A directed cycle is not a Hamiltonian path and there can be cancellation between different covers.

In a topological order for a transitive tournament, B is triangular with diagonal 1. The identity cover is the only one, so det B=1. The loopless adjacency instead has determinant 0 on a nonempty transitive order. These are different roles: **loops supply fixed points; transitive order kills nontrivial return cycles.**

### An exact converse and a local test

Put S=A−Aᵀ and K=[[S,1],[−1ᵀ,0]], where the last site is a marked reference. Integer arithmetic gives 2B=I+S+J. Eliminating the reference vertex therefore gives

    2^n det B = det(I+K) = Σ_(even U subset [n+1]) Pf(K[U])².

The second equality is ordinary principal-minor expansion, since odd skew minors vanish and even ones are squared Pfaffians. Every nonempty Pfaffian in this sum is an odd integer: its signed terms are ±1 and there are an odd number of perfect matchings on an even number of vertices. The empty Pfaffian is 1. So the 2^n even subsets give a floor of exactly one after normalization. This is also the inherited discriminant on the new rooted tournament: adjoining a sink turns the reflexive determinant into a skew discriminant.

For an ordered triple i<j<k, the four-site Pfaffian on those vertices and the reference is S_ij−S_ik+S_jk. It has absolute value 3 iff the triple is a directed triangle, otherwise 1. Since every squared summand is ≥1, a directed triangle cannot be canceled in the determinant's excess above its floor. A tournament without directed triangles is transitive. Thus det(I+A)=1 **if and only if** the tournament is transitive. Applied to every principal submatrix, this gives coefficientwise det(tI+B)≥(1+t)^n, with equality iff transitive. In fact the coefficient of t^(n−3) is binom(n,3)+c₃(T).

## 2. What every cut and shift can still forget

A cut switch uses d∈{±1}^n, D=diag(d), and S_D=DSD, reversing the arcs across the cut. Define the labelled determinant profile P_S(d,t)=det(tI+I+A_D). This is richer than one determinant, but it has an exact ceiling:

    P_S=P_T for all cuts and shifts     iff     S²=T².

In fact the **directed-triangle count under cuts already has this same information**. For c(d)=c₃ of the switched tournament, the triple-indicator expansion gives

    4 c(d) = binom(n,3) + Σ_(i<j) (S²)_ij d_i d_j.

For i,j the terms come from the third vertices k, with signed contribution −S_ik S_jk. This is (S²)_ij after summing k. The diagonal is −(n−1). In particular, the mixed difference of c over no flips, each of i and j, and both flips recovers exactly (S²)_ij. At most 1+n+binom(n,2) named cut-triangle probes suffice.

Conversely put r=1+2t and f(r)=det(rI+S). Conjugate by D and apply the rank-one determinant lemma:

    P_S(d,t)=2^(−n) f(r) [1 + dᵀ(rI+S)^(−1)d]
            =2^(−n) f(r) [1 + r dᵀ(r²I−S²)^(−1)d].

The skew part of the inverse drops in the quadratic form. The first factor is the unique monic polynomial with square det(r²I−S²). Hence knowing S² determines the full profile, including singular shifts by polynomial continuation. For n≥3 the coefficient of t^(n−3) recovers c(d) as above. Orders n≤2 have a constant S² at each order, so the equivalence also holds there. This is a labeled result, not an unlabeled principal-minor reconstruction theorem.

**Concrete boundary at six vertices.** Under the increasing-pair lexicographic edge-mask convention (bit 1 reverses the forward edge), masks 85 and 186 have identical S². Their counts of Hamiltonian paths are **17 and 13**, so they are not isomorphic even up to converse. Their unswitched reflexive polynomial is

    t^6+6t^5+15t^4+24t^3+24t²+14t+4.

They also match at every named cut and shift. Thus no function of the entire cut/shift determinant profile can recover H on all tournaments. This is stronger than a collision of single spectra. It does not conflict with the [full marked odd-cycle packing](../magic_square_marked_splice_20261206/SPLICE.md): that observable retains other contact products.

There is a useful special case. Switch signs d on the transitive order 1,…,n and let b be the number of changes between consecutive signs. Then det(I+A_D)=1+floor(b/2). To see this at r=1 solve (I+S)x=d: subtract adjacent equations to get x_i=(d_i−d_(i+1))/2 for i<n and x_n=(d_1+d_n)/2. The scalar dᵀx equals ||x||² because S is skew. Also det(I+S)=2^(n−1) by adjacent row differences. Substitute to obtain (1+b+[d_1=d_n])/2. Thus this determinant reads paired sign changes, not the full location or length of the sign runs.

## 3. How general matrix identities can be drawn without identifying the readouts

Over a commutative coefficient ring, start with an ordered multi-shore **transitive** tournament scaffold, admit weighted forward arcs (including weight 0), and use I as stay-put. This is genuinely universal as a representation: an arbitrary rectangular matrix M is the weighted block from a source shore to a sink shore, so its entries and all its minors are visible in the associated upper-unitriangular matrix even though that matrix's own determinant is 1.

- **Product:** on three shores, A on 1→2 and B on 2→3, the two-step path matrix from 1 to 3 is AB. Even with the reflexive diagonal kept explicit, in the elementary block matrix notation U_ij(X)=I+E_ij(X) one has [U_12(A),U_23(B)]=U_13(AB), with commutator XYX⁻¹Y⁻¹. Inverses of the two elementary moves just negate their arc weight blocks.
- **Cauchy–Binet:** for each pair of selected outer shores, signed families of two-step paths meeting at a middle vertex cancel by the tail swap. Families using distinct middle sites give exactly the sum of products of the two minors, with middle order fixed. This is the layer case of the [Gessel–Viennot path determinant](https://people.brandeis.edu/~gessel/homepage/papers/pp.pdf).
- **Schur complement:** eliminating an invertible weighted interior replaces the outer block by its exact boundary response D−CA⁻¹B and multiplies the determinant by det A. This is why the primary objects in the midpoint work were ordered marked contacts, not scalar block determinants.
- **Polynomial expressions:** labelled weighted paths give addition by disjoint parallel routes and multiplication by serial gluing. One may use extra intermediate vertices to avoid multiple arcs. This encodes any finite polynomial expression in matrix entries, including determinant expansions, on an ordered scaffold. It does not assert that unweighted tournament types, ordinary metagraph lines, or a single reflexive determinant carry all matrix identities without weights, order, or marked shores.

The two geometries complement one another. Ordered forward routes carry matrix algebra without any return cycles; the reflexive tournament determinant measures signed returns once real cycles are allowed. The cut-profile theorem identifies exactly how much of those returns this observer still sees.

## Replay

Run node check.js. It checks the Pfaffian identity, transitive floor and switched triangle mixed differences over all labelled orders 1–5; it independently verifies the six-vertex witness, both Hamiltonian totals and every cut polynomial.
