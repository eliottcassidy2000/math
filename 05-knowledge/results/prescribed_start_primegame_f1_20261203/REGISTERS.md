# A two-flip tournament register, its Ferrers ranks, and PRIMEGAME

For a tournament T put d(v)=outdegree(v), P_T(x)=Σ_v x^{d(v)}, and S(T)=Σ_v binom(d(v)+2,3). The latter is the sum of the tetrahedral scores over **all** vertices. Write C for a directed triangle, I for one vertex, and A⊕B for the ordinal sum with the arcs crossing from A to B. A Hamiltonian path is directed and uses each vertex once. The register below uses isomorphism classes of genuine tournaments.

## A four-vertex realization of the 14-vertex edit

**FINITE-EXACT.** The inherited cube with parameters (1,1,1) has its four marked degrees (4,6,6,6) change to (5,5,5,7), up to order. Four arc reversals move its marked score from 188 to 189. Each board has 79 directed triangles. Its raw Hamiltonian path count changes from **3,128,821 to 3,724,215**. The total degree polynomial difference is x⁴(x−1)³. This recovers the stated witness directly from its integer parameters. [Original cube construction](../grh_triangle_invisible_score_compiler_20261203/README.md) · [Exact path-count replay](registers_check.py)

**PROVED.** The same cubic finite difference occurs already in

    Z₀ = C⊕I,       Z₁ = I⊕C.

Their degree multisets are {0,2,2,2} and {3,1,1,1}, so P₁−P₀=(x−1)³. Both have one directed triangle, three Hamiltonian paths, and zero change in the first two degree moments. Their all-vertex scores are 12 and 13.

To do this on the same four physical vertices, write a→b→c→a for the initial triangle and s for the sink. Reverse a→s and b→c. Vertex c becomes the source and the other three form a triangle. Doing the a→s reversal first gives two triangles in the intermediate board. Doing b→c first gives zero. In a larger tournament the same operation works on consecutive ordinal-sum components. Every external vertex has the same relation to all four edited vertices. Their degree shift is uniform, their cubic gain remains one, and all cyclic triangles meeting the outside retain their status.

Four vertices and two reversals are minimal for a positive **unmarked** cubic gain at constant triangle count. On at most three vertices triangle count determines the class. In general reversing an arc u→v changes Σ binom(d,2) by d(v)−d(u)+1. Preserving triangles in one flip forces d(u)=d(v)+1, so it interchanges their outdegrees and leaves the entire degree multiset fixed. The least possible maximum excursion of the triangle count along a unit edit is consequently one. The two-flip construction attains it.

## A Ferrers diagram whose boxes are actual arc edits

**PROVED.** Form ordinal words with k copies of C and ℓ copies of I, giving N=3k+ℓ vertices. Define A(w) as the number of pairs in which I precedes C. Then

    triangle count = k,            Hamiltonian paths = 3ᵏ,
    S(w) = S_min + A(w),           0 ≤ A(w) ≤ kℓ,
    S_min = binom(N+2,4) − k(ℓ+2) − 3 binom(k,2).

Every word is a distinct isomorphism class. Strongly connected components of a tournament have an intrinsic linear order, and these components are precisely its copies of C and I. Cyclic triangles lie inside components. Every Hamiltonian path visits the components in order, and each C gives exactly three internal paths.

**Intrinsic characterization and symmetry.** These words are precisely the tournaments in which cyclic triangles have pairwise disjoint vertex sets. For a directed triangle, an outside vertex with both kinds of contacts forms a cyclic triple with two triangle vertices: traverse the triangle until leaving the set it beats. Thus under the disjointness hypothesis every triangle is a module. Contract all these modules. A directed triangle of contracted vertices would lift to a cyclic triple of the original board. It would either meet a contracted triangle or give a previously uncontracted cyclic triangle. The quotient is therefore acyclic and totally ordered. In particular, a prescribed, labelled disjoint pattern of k cyclic triples and ℓ remaining vertices has exactly 2^k(k+ℓ)! labelled realizations: choose the cyclic orientation on each triple and order the distinguishable components. On each board Aut(T) is the product of k cyclic groups of order three. Rotations act independently and simply transitively on its Hamilton paths.

In the minimum word CᵏI^ℓ, replace each C provisionally by three ordered singletons. The resulting transitive tournament has score binom(N+2,4). Restoring a C with s vertices following it replaces degrees (s,s+1,s+2) by three copies of s+1. The loss is s+2, by the second difference of binom(d+2,3). Summing over s=ℓ,ℓ+3,…,ℓ+3(k−1) gives the formula. An adjacent CI→IC increases A by one and makes the two real reversals above. Every word except I^ℓCᵏ contains such a pair. Its exact starting score and a unit successor can therefore be prescribed anywhere in this interval except at the upper endpoint, which is realized without a further successor in the family.

For the jth C record the number of preceding I's. These k row lengths, read in reverse order, form a Ferrers diagram in a k-by-ℓ rectangle, of area A. The correspondence is bijective. A legal CI→IC adds one outer corner box. Thus each individual **Schubert cover** in the Grassmannian rectangle order has a labelled two-arc realization, and the rank enumerator of these tournament classes is the Gaussian binomial:

    Σ_w q^{S(w)−S_min} = [k+ℓ choose k]_q.

In an echelon chart for k-planes, take pivot columns at the C positions and allow the nonpivot entries on the left of each pivot that are outside the other pivot columns. This gives exactly A free coordinates. Over a finite field of order q the chart has q^A points. At q=1 the polynomial counts one object per word, in bijection with coordinate k-planes indexed by pivot positions. This is an explicit counting-polynomial interpretation of the field-with-one-element viewpoint. The tournament records the chart index. A choice of finite-field entries is additional data. [Postnikov's notes on Grassmannians and the Gaussian binomial](https://math.mit.edu/classes/18.095/2012IAP/Lecture09_postnikov.pdf)

| N | k | ℓ | attained absolute S | gain width | common H | distinct classes |
|---:|---:|---:|---:|---:|---:|---:|
| 7 | 1 | 4 | 120–124 | 4 | 3 | 5 |
| 21 | 3 | 12 | 8,804–8,840 | 36 | 27 | 455 |
| 21 | 4 | 9 | 8,793–8,829 | 36 | 81 | 715 |
| 63 | 10 | 33 | 676,555–676,885 | 330 | 59,049 | 1,917,334,783 |
| 63 | 11 | 30 | 676,523–676,853 | 330 | 177,147 | 3,159,461,968 |

These k maximize k(N−3k) for the indicated N within this family. The earlier 63-vertex radix construction attains gains 0 through 255 at a different absolute score and triangle count. The rectangle gives successive individually addressable unit edits, while the radix groups perform place-value jumps. The prescribed starts here are for S. In fact H is constant on each entire rectangle, and the number of tetrahedral summands in S scales with N. Applying this result to a prescribed Chan–Pak count or a five-row Pollock representation still requires an additional construction. [63-vertex place-value construction](../grh_shared_reservoir_products_20261203/README.md)

**What the complete entropy table forgets.** Take a rectangle word T and reverse *every* arc on the same labels. Every labelled cyclic-triple indicator stays fixed, as does H. For every labelled cut X the two terms in the whole-site entropy E(X)=rank₂ A[X,Xᶜ]+rank₂ A[Xᶜ,X] exchange under transpose, preserving its entire table. The new component word is the old one in reverse order, so its area is kℓ−A. Hence two boards can agree in all three observations while their all-vertex starting scores differ by kℓ, including **330 on 63 vertices**. Within this family the same triangle data do recover H exactly. Adding the component order determines the remaining Ferrers area. [Repository whole-site cut convention and the six-site Hamiltonian ambiguity](../chanpak_absolute_entropy_27_31_33/README.md)

## Decoding an arithmetic register from an unmarked tournament

**PROVED.** Fix m binary slots, each a copy of Z₀ or Z₁, in an ordinal sum. Index the slots from right to left starting at zero, so the outside outdegree of slot j is 4j. For bits b_j the unmarked polynomial is exactly

    P_T(x) − P_all-zero(x) = (x−1)³ Σ_{j=0}^{m−1} b_j x^{4j}.

Hence the single integer P_T(2)=Σ_v 2^{d(v)} determines every bit: subtract the known all-zero value and read the base-16 digits. P_T(2) counts pairs consisting of a vertex and an arbitrary subset of its outneighbors. For nonempty subsets the distinguished vertex is the unique source of the selected set together with that vertex. Its interpretation and decoding use no vertex labels. Every endpoint in this register has m directed triangles and 3^m raw Hamiltonian paths.

For a prime exponent 0≤e<2^h take its h-bit reflected Gray encoding g(e)=e XOR floor(e/2). An increment changes exactly the bit at the position of the least significant one of e+1; a decrement uses the position for e. This follows by XORing neighboring binary strings and then XORing the shifted neighboring strings. The code is invertible by taking prefix XORs from the high end. Fix the allocation of slots to primes as part of the program's memory layout.

For a finite prefix of Conway's ordered PRIMEGAME execution choose h_p large enough for every exponent encountered, allowing one slot for unused primes. Encode the ten program prime exponents in m=Σ h_p slots, on 4m vertices. Decode the exponents, choose the first denominator dividing the current number and execute that instruction. Numerators and denominators are squarefree and reduced, and each instruction involves at most five distinct primes. Each changed exponent therefore toggles one four-vertex slot, implemented by two reversals. At most **ten actual arc reversals** implement one priority instruction. The triangle count at instruction endpoints is m. Completing one slot before starting the next keeps the intermediate triangle count in {m,m+1}, by choosing the order locally, in either direction. The bound ten is attained for 78/85 in this disjoint Gray-slot code. Any encoded start in the declared range is allowed; the next state must also fit the chosen layout. The construction provides the guard by an exact global readout and prescribes a move at that guard. The unadorned tournament has no stipulated autonomous evolution law. [Conway's program and seed theorem, p. 4](https://gwern.net/doc/cs/computable/1987-conway.pdf) · [Repository exact interpreter](../session126_primegame_symmetry_20261031/primegame/fractran/verify_primegame.py) · [Previous formal-return versus priority distinction](../metagraph_primegame_20261102/PRIMEGAME_FANO.md)

**FINITE-EXACT.** In the first 3,000 instructions from the standard seed 2, the checker recovers each enabled instruction from the tournament degree evaluation and independently checks it against integer division in Conway's priority order. It encounters the pure-power exponents 2, 3, 5, 7, 11 after the seed. The two-flip register above preserves the raw Hamiltonian count at every instruction boundary, including these prime outputs.

## How deep a census does a bit need?

**PROVED.** Let U₀=Z₀, V₀=Z₁ and recursively let

    U_{r+1} = U_r⊕V_r,      V_{r+1} = V_r⊕U_r.

On 4·2^r vertices the two boards agree in the number of copies of **every unlabelled induced tournament** on at most r+3 vertices. They first differ at order exactly r+4. They also have identical full Hamiltonian-path counts, 3^{2^r}.

For any tournament T, form D(T)=Σ_{W⊆V(T)} [T[W]] in the graded algebra with basis unlabelled tournament classes, multiplication induced by ordinal sum and identity the empty class. The homogeneous coefficient of each class is its induced copy count. Subsets split independently across an ordinal join, so D(A⊕B)=D(A)D(B). U₀,V₀ agree through degree 3 by their size and cyclic-triangle count. If X=D(U_r), Y=D(V_r) and X−Y begins at degree d, then

    XY−YX = (X−Y)(Y−1) − (Y−1)(X−Y)

begins in degree at least d+1. This gives the agreement by induction.

For sharpness, write Δ_r=P_{V_r}−P_{U_r}. From P_{A⊕B}=x^{|B|}P_A+P_B one gets

    Δ_r(x) = (x−1)³ ∏_{j=0}^{r−1}(x^{4·2^j}−1).

The coefficient of (x−1)^{r+3} equals 4^r·2^{binom(r,2)}, which is nonzero. The coefficient of (x−1)^k in P_T is Σ_v binom(d(v),k), exactly the number of (k+1)-subsets with a source for k≥1. Thus the combined source-containing classes distinguish the boards at the claimed first order. Their Hamilton counts follow by multiplication along ordinal components.

**Consequence on the actual prime-generating orbit.** Replace every Gray slot in the preceding compiler by U_r or V_r. All inputs in one fixed such layout have identical induced counts through order r+3, and identical total Hamiltonian count, by multiplicativity in the graded algebra. In particular the consecutive standard seed states 2 and 15 match in all those observations, while their next instructions are respectively 15/2 and 55/1. Meanwhile P_T(2) still recovers every bit: subtract the all-U baseline, divide by Δ_r(2), and read the digits in base 2^{4·2^r}. Changing a bit now costs 2·2^r real arc reversals, since its two length-2^r bit words are complements. At most 10·2^r reversals implement an instruction. Thus an arbitrarily prescribed fixed census depth can miss a decision on the standard orbit, even together with raw H. Unbounded-order information in the single unmarked evaluation suffices for this encoding.

Reproduce from this directory with `python3 registers_check.py`. It counts Hamilton paths by an exact subset recurrence, builds the two physical tiles, and checks each rectangle with 1≤k≤4 and 1≤ℓ≤6. It compares full canonical induced censuses at r=0,1, and independently checks the first separating source count for r=0,…,7. The all-order results follow from the displayed proofs.
