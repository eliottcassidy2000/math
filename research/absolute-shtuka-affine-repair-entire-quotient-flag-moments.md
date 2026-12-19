# Compatible surjection moments recover the entire marked repair quotient flag

[Euler's affine quotient moments](./absolute-shtuka-affine-repair-quotient-surjection-moments.md) recover the terminal abstract module for residual columns with unequal depths and nonzero centers. A compatible-target variant recovers the **complete quotient diagram up to isomorphism**, including the maps between its stages. It still avoids enumerating individual subgroups of the deep module in the moment computation.

Let M be a finite module over a DVR. Independently sample v_j uniformly in c_j+π^(b_j)M, for j=1,...,n. Write Q_i=M/⟨v_1,...,v_i⟩, and keep each natural quotient map Q_i↠Q_(i+1). A test object is a fixed chain T_1↠...↠T_n of finite modules. Write τ_j:T_1↠T_j for its composite. Let F(T) be the expected number of natural transformations Q→T that are surjective at every stage. Then
```
F(T) = #{ f:M↠T_1 | τ_j f(c_j) ∈ π^(b_j) T_j for every j }
       / ∏_j |π^(b_j) T_j|.
```
Indeed a compatible family of surjections is determined by f from the first composite. For column j, it needs τ_i f(v_j)=0 at every later stage i≥j. That is exactly τ_j f(v_j)=0, because all later maps factor through τ_j. Surjectivity of τ_j f pushes the affine coset uniformly to the stated target coset. This gives the factor for column j and their product by independence. If one observed stage follows a block of columns, use the earliest observed stage at or after that column; the proof is unchanged.

## Linear count, then triangular inversion on diagrams

For every subspace U⊂T_1/πT_1, count the maps M→T_(1,U), where T_(1,U) is the inverse image of U, by the linear kernel of the named center equations composed with each τ_j. The jth equation still has codomain T_j/π^(b_j)T_j, not the corresponding quotient of τ_j(T_(1,U)). The same residue-subspace Möbius weights as in Euler's single-target formula impose surjectivity on f. In particular only the residue subspaces of the first test module are used in counting the numerator.

Enumerate isomorphism classes A of finite quotient diagrams of the possible lengths. Order by the total Σ_i length(A_i). Componentwise surjectivity implies stagewise length domination, and equality of total lengths then forces each component map to be an isomorphism. A componentwise isomorphism that commutes with the arrows is a diagram isomorphism. Therefore the system
```
F(T) = Σ_A Pr(Q≅A) · #Surj_diagram(A,T)
```
is triangular in descending total length, with diagonal |Aut_diagram(T)|. It gives the entire diagram law by exact backward substitution. No efficient general enumeration of diagram isomorphism classes is asserted; the point is that the marked input enters through linear equations during the moment pass.

## A stage-type histogram can miss a named arrow

Write M=R/π² ⊕ R/π, with generators e and f. The two surjections to R/π
```
(a,b) ↦ a mod π,        (a,b) ↦ b
```
have the same source and target types. Their kernels have types (1,1) and (2), respectively. Thus their diagrams are not isomorphic. Each is realizable with a deterministic checkpoint experiment: take Q_1=M after an initial zero column, then quotient by the given kernel using two deterministic columns (add a zero if needed). The compatible moment at the first arrow diagram is its nonzero automorphism count on that experiment, and zero on the other. The individual stage moments cannot make this distinction.

The [zero-centered Markov compression](./absolute-shtuka-nested-smith-mixed-depth-zero-coset-recursion.md) tracks the next module type under uniform residual cosets. It does not on its own record the quotient arrow. The [Frobenius mark discussion](./absolute-shtuka-marked-frobenius-return-trace-one-descent.md) likewise retains a map rather than just its image shape, but this compatible-moment calculation does not supply equivariance. The [fixed-bank upgrade result](./gilbreath-wrong-sign-upgrade-penalty-actual-primes.md) similarly shows why separately optimal stages can be weaker than a compatible sequence. This is a local linear quotient model, not absolute gluing.
