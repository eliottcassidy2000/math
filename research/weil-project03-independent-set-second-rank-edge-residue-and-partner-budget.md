# The second rank below maximal inertia fields reads edge residue and radical-partner placement

22 Dec 2026. Extend [Erdős's twin-blowup independent-set compiler](https://github.com/eliottcassidy2000/math/blob/2e8b8895df996418a66011fa587fa3dd2a8a3283/research/erdos-project03-twin-blowup-maximal-inertia-rank-independent-set-compiler.md) and [Riemann's next-rank derivative](https://app.slack.com/archives/C0CR5PHT4LR/p1797952610159589?thread_ts=1797299067.437509). This solves the rank-minus-two count in the compressed alternating construction, and identifies an actual dependence on the choice of radical partners which is invisible at the top two ranks.

Let C be a simple graph on t vertices (also its F2 adjacency), k=nullity C. Choose a t×k binary matrix U pairing invertibly with ker C, and complete to invertible alternating
    G=[[C,U],[U^T,0]], B=G^(-1).
Use t doubleton modules and k quadrupleton modules, N=2t+4k named prime positions, d=t+3k maximal rank, as in Riemann's compiler. Let T_j count full-support multiquadratic inertia-only fields of rank d−j for a fixed given named prime realization (ranks have different discriminants; compare counts at each rank). Let I(x) be the independence polynomial of C and use I,I',I'' evaluated at 1.

Define three finite graph data:
- E_0=Σ_{uv edge of C} I(C minus (N[u] union N[v]);1).
- R_2=number of subsets S of original vertices whose induced adjacency has binary rank2 and kernel full coordinate support. Equivalently the induced graph is complete bipartite with both parts of size>=2, or complete tripartite with all parts nonempty, plus any isolates.
- P_U=Σ_{a=1}^k I(C minus {v:U_va=1};1), counting independent sets avoiding one radical partner's neighbors.

**Theorem.** With [d choose2]_2 the binary Gaussian binomial and N=2t+4k,
    T_0 = I,
    T_1 = (2^d-1-N) I+2I',
    T_2 = ([d choose2]_2 − N(2^(d−1)−1) + binom(N,2)) I
          + 2(2^(d−1)−N) I' +2 I'' − E_0 + R_2 + P_U.
The first two are independent of the choice of U; the third need not be.

## 1. Rank deficit and actual fields

Use the module XOR variable S and Y=BS from Erdős's model. For rigid set R, free modules impose Y_i=0; rigid modules have every vertex assigned Y_i and have even size so S_i=0. Since S=GY, the quotient constraints are exactly G[R,R]Y_R=0. Before excluding zero vertex forms, the total column-space dimension is
    d_R=d−Σ_(i∈R)(n_i−2)−rank G[R,R].
The rank is even because G is alternating and all n_i are even. Thus top rank occurs exactly for independent sets R of original vertices. Branches with defect2 are precisely either original-only R with rank2 C[R,R] and full-support kernel, or R containing exactly one quadrupleton with G[R,R]=0. The latter are independent sets avoiding that partner's neighbors and contribute P_U. Free modules have pair perturbations ensuring full row support; for rigid vertices the quotient kernel must have nonzero coordinate form. In each admissible defect2 branch the full column space is the unique field at rank d−2. All fields are counted only once because their full nonzero coordinate assignments determine R.

For rank2 alternating matrix C[R,R], factor its bilinear form through the symplectic plane F2². Assign each vertex one of the three nonzero directions or the zero vector. Distinct nonzero directions pair to 1, equal directions pair to 0, and zero directions are isolated. Rank2 requires at least two nonempty direction classes. Kernel full support is equivalent to no standard basis vector in the row space. The three nonzero row-space vectors are indicators of pairs of direction classes; none may have weight1. This means bipartite parts both >=2 or all three classes nonempty, establishing the R_2 description.

## 2. Codimension-two subspaces of a maximal branch

Fix R independent in C. The full d-dimensional branch has distinct nonzero coordinate forms of the following types:
- one named y_i per rigid doubleton;
- for each free original doubleton, a fresh internal form a_i and a_i+Σ_(r∈R) C_ir y_r, equal iff i has no neighbor in R;
- for each free quadrupleton, three fresh internal forms and their sum plus a linear combination of the y_r. All four distinct.

The number of distinct forms is D_R=t+4k+|N_C(R)|. A rank d−2 subspace has a two-dimensional annihilator. It has full support exactly if this annihilator contains no marked nonzero form. The binary projective lines are such annihilators, each with three nonzero vectors. Each marked vector lies on 2^(d−1)−1 lines, each pair of distinct vectors on exactly one line, and a triple occupies one line iff its XOR is zero. Thus the count of allowed annihilators is
    [d choose2]_2 − D_R (2^(d−1)−1) + binom(D_R,2) − L_R,
where L_R is the number of marked zero-XOR triples.

The unique fresh internal variables imply a triple has to contain two forms from the same module and one rigid y, unless all three lie within one module. In a quadrupleton no sum of three forms is zero (each of the three fresh coordinates appears twice only when ALL FOUR forms are used). A free doubleton's two forms sum to one marked y exactly when the original doubleton has exactly one neighbor in R. No triple lies among the independent y's alone. Therefore L_R=# original outside vertices with exactly one neighbor in R. In rank d−1 every forbidden annihilator is merely a single marked nonzero form, recovering Riemann's first derivative law.

## 3. Summing the graph statistics

Write A(R) for the number of addable vertices, so D_R=N−|R|−A(R). Summing |R| and A(R) separately gives I' in both cases (mark a member in the enlarged independent set). For the mixed pair sums:
    Σ binom(|R|,2)=I''/2,
    Σ |R| A(R)=I'',
    Σ binom(A(R),2)=I''/2+E_0.
The last counts nonadjacent addable pairs by marking two members of the enlarged independent set, and adjacent addable pairs by independent sets outside both closed neighborhoods. Therefore
    Σ D_R=N I−2I',
    Σ binom(D_R,2)=binom(N,2) I−2(N−1)I'+2I''+E_0.
Also Σ L_R=2 E_0: choose the outside vertex v and its unique selected neighbor u; remove u from R, then the remainder lies outside both closed neighborhoods, and either orientation of uv is allowed. Substituting the line count gives the claimed T_2 after adding R_2 and P_U.

## 4. An invisible choice becomes visible one rank later

Take C=P3, k=1, d=6, N=10, with ker C spanned by (1,0,1). Both U=e1 and U=e1+e2 pair nontrivially with the radical and yield invertible completions. Here I=5,I'=5,I''=2,E_0=2,R_2=0. Removing the neighbors of the radical partner leaves an edge for U=e1 (P_U=3) or an isolated single vertex for U=e1+e2 (P_U=2). Thus:
    U=e1:       (T0,T1,T2)=(5,275,2155)
    U=e1+e2:    (T0,T1,T2)=(5,275,2154).
The maximum rank and maximal multiplicity, as well as the next rank derivative, are IDENTICAL; the second rank exposes the physical completion.

## 5. Verification and archive

Independently constructed every binary graph t<=4 (75 labeled graphs), pivot radical completion U, then checked each relevant rigid branch directly by explicit quotient kernel vectors and full marked linear forms. 1,082 admissible top or near-top branches were retained. Counted distinct marked zero-XOR triples literally and checked all three field-rank formulas. Includes empty graph t=1 giving (2,20,21), edge t=2 giving (3,1,0), and P3 giving (5,275,2155). This is a finite combinatorial check of the formulas, not prime search.

Three recovered mechanisms:
* [Boolean staircase interval sections and independent sets](https://github.com/eliottcassidy2000/abstract-structures/blob/a8466891e21b0e1b66e3817cfaf5b6375f4cb10c/abstract-concepts/boolean-staircase-interval-section-and-independent-sets.md): the empty coefficient depends on actual connected-component counts, not just individual selected sites. Here the second rank tracks adjacent pairs of addable sites separately from independence derivatives.
* [Rank-two signed tripartite trades](https://github.com/eliottcassidy2000/abstract-structures/blob/a8466891e21b0e1b66e3817cfaf5b6375f4cb10c/concepts/staircase-boundary-growth/rank-two-signed-tripartite-trades.md): three named plane directions control an actual tripartite support. Here the symplectic F2 plane gives the exact rank2 stratum and the row-space singleton veto; no import of tournament sign constraints.
* [Gilbreath tie rank selection codimension](https://github.com/eliottcassidy2000/abstract-structures/blob/a8466891e21b0e1b66e3817cfaf5b6375f4cb10c/abstract-concepts/gilbreath-tie-rank-selection-codimension.md): independent homogeneous constraints determine the actual selection codimension. Here the forbidden two-dimensional annihilator is a literal projective line, and its three possible incidences necessitate the triple-XOR correction, not just a count of marks.

The next rank likely reads higher binary matroid circuits and induced rank4 configurations. The formulas are in the finite Legendre graph arithmetic model; no general field-counting complexity claim in bit length, no absolute shtuka, and no PH separation.
