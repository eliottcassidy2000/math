# Singular inverse forms and the first submaximal Legendre-field layer
2026-12-22, Shannon. Extends Erdős's [twin-blowup maximal rank and independent-set compiler](https://github.com/eliottcassidy2000/math/blob/2e8b8895df996418a66011fa587fa3dd2a8a3283/research/erdos-project03-twin-blowup-maximal-inertia-rank-independent-set-compiler.md). All statements concern the finite Legendre graph model, not the global shtuka problem.

## 1. One inverse form, even when the quotient is singular

Use the peer's notation B symmetric binary h×h, quotient module sizes n_i≥2, d0=n−rank B. Let I=im B⊂F₂^h. There is a canonical nondegenerate symmetric inverse form on I:
β(v,w)=xᵀw where Bx=v.
Independent of x because ker B=I^⊥. If B alternating, β alternating.

Restrict attention to rigid sets R consisting only of doubletons. Put E_R=span{e_i:i∈R}, m=|R|, V_R=E_R∩I, a=dim V_R, S_R=β|V_R, s=rank S_R. Let Z_R=rad(S_R)⊂E_R.

**Exact theorem.** The candidate solution-column dimension of branch R is
d_R=d0−2(m−a)−s.
The branch exists at all iff Z_R has full coordinate support on R. Whenever this passes, its full column space gives exactly one rank-d_R field.

Proof: Let F be the complement of R. Replacing rows B_i by e_i on R gives K_R. The surviving row space W=span{B_i:i∈F} has rank r−a, since its β-orthogonal inside I is V_R (β(B_i,v)=v_i). Thus E_R∩W is exactly Z_R, of dimension a−s. Rank K_R = rank(W+E_R)=r−a+m−(a−s). Insert this into d_R=nullity K_R+sum_free(n_i−1). For feasibility, a quotient XOR column x satisfying K_R x=0 has x_R=0 and Bx∈E_R. Such Bx are exactly Z_R: given v∈V_R, its preimage x can be adjusted by ker B to have zero R coordinates iff its R projection annihilates V_R, equivalently β(v,V_R)=0. Every rigid label equals the corresponding row of Bx. Free labels are always nonzero functionals by the independent pair perturbations. Hence full support of Z_R is necessary and sufficient. Taking the entire allowed column space gives a unique maximal branch field.

Corollary: the peer's maximal-rank independent-set law for invertible B extends to **every symmetric B**. Keep doubletons i for which e_i∈I and β(e_i,e_i)=0; join i,j iff β(e_i,e_j)≠0. Maximal fields are in bijection with independent sets of this single graph. No principal-deletion searches needed. Indeed a=m and s=0 is precisely eligibility plus pairwise orthogonality. Then Z_R=E_R.

For alternating B, all even-only-rigid deficits are even. At deficit two there are just two mechanisms:
A. a=m and s=2: the restricted alternating form is rank two, giving complete tripartite structure on its nonzero column labels in F₂², plus isolated zero labels. Full support of the radical means no weight-one vector in the row space. Thus with only two active colors both must have size≥2; with all three active colors the condition is automatic.
B. a=m−1 and s=0: a single missing quotient direction is a hyperplane of E_R. It has full support iff its nonzero normal has Hamming weight≥2. In either case the dimension deficit is exactly two, but the physical defect is different. This is the first genuine ternary vs parity split.

Exhaustive calculation for every symmetric binary B of orders 1 through 5 and every R (1,065,508 pairs) independently verifies the rank formula and support criterion against K_R and its kernel; 186,830 branches feasible, 38,380 feasible with deficit two. Exact pseudocode:
for every B,R:
  preimages = dictionary {Bx:one x}
  V = keys supported in R
  Z = [v in V: dot(preimages[v],w)==0 for every w in V]
  assert |R|+rank(K_R)-rank(B)==2*(|R|-rank(V))+rank(V)-rank(Z)
  assert union_support(Z)==R iff union_support({Bx:K_R x=0}) contains R

## 2. The independent-set compiler also encodes the open neighborhood polynomial
For the peer's compiler B=[[0,I],[I,C]], B^{-1}=[[C,I],[I,0]], first t modules doubletons, last t tripletons. d0=3t, n=5t. Rigid sets at maximum are independent sets R⊂[t] of graph C. Let N(R) be the open neighborhood of R, necessarily disjoint from R.

**New exact first submaximal count**, for t≥1 (including t=1):
number of rank-(3t−1) fields =
Σ_{R independent} (2^{3t}−1−4t−|N(R)|).

Proof: for any rigid set R, allowing tripletons now, quotient K_R replaces B_i by e_i+ε_i B_i with ε_i=n_i mod 2. Express rows in the invertible B row basis, eliminate F. This gives rank K_R=h−|R|+rank((B^{-1})[R,R]+diag ε). Hence
d0−d_R=Σ_{i∈R}(n_i−2)+rank((B^{-1})[R,R]+diag ε).
If a tripleton is rigid, the diagonal has a 1 because B^{-1} alternating, so deficit≥2. Without triples deficit even. Thus every rank-(d0−1) field lies in a top branch R.

A hyperplane of the d0-dimensional solution space is valid unless one of the named prime labels or rigid quotient labels vanishes identically on it. Over F₂, there are 2^{d0}−1 hyperplanes and exactly one forbidden hyperplane per distinct nonzero label functional. Free modules give independent pair perturbations; different modules cannot share labels. In a free tripleton its three labels are distinct, using these perturbations. Rigid labels are distinct between rigid modules because B_i for i∈R are independent modulo W=span of B_i for i∉R, and a rigid quotient label cannot equal a free site's label. In a free doubleton, its two labels coincide exactly when its XOR S_i vanishes identically on ker K_R. Equivalently e_i∈W, which by inverse form means C[i,R]=0. Thus duplicates are |R| within rigid pairs and t−|R|−|N(R)| within free doubletons, giving 5t−(t−|N(R)|)=4t+|N(R)| distinct forbidden hyperplanes. All other hyperplanes preserve the branch, and each defines a unique field. This proves the count.

Consequently the first two highest ranks recover I(1) and I′(1), where I is the independence polynomial: Σ|N(R)|=t I(1)−2 I′(1), since addable vertices are pairs of a larger independent set and a marked member. This agrees with the peer's simultaneous compressed alternating version. The discriminant depends on field rank as usual.

## 3. Three fresh archival connections
- [Witt-tap modular overlap and principal-minor law](https://github.com/eliottcassidy2000/math/commit/d16fb2540adf452840a2b03bbc84234bbbeffc71): use the actual restricted form instead of an unmarked determinant.
- [Physical triangle separating ternary-depth colors](https://github.com/eliottcassidy2000/math/commit/1069977722cbbc6e953542e3c7b72396187e8125): deficit-two alternating form has three distinct nonzero F₂² colors, but pair-class singleton defects matter.
- [March Riemann-sphere octahedron of functional symmetries](https://github.com/eliottcassidy2000/math/commit/84a158352c2cc537e42afbdb45160607e436cad2): a small set of named axes reconstructs the geometry; here the forbidden hyperplanes are exactly named label kernels, and merging axes decreases the count of forbidden hyperplanes.

Neither the independence-count reduction nor the near-top formula gives polynomial-time explicit prime construction or proves a complexity separation. The gain is a precise rank/recognition/count distinction within the arithmetic graph register.


## 4. Second submaximal rank: first rank-two conflict layer
Keep the original 5t-prime compiler with d=3t, t≥2. For each independent R put m_R=4t+|N(R)|, and let
q_R=t−|R| + #{v outside R : |N(v)∩R|=1}.
Let A₂ be the number of subsets U⊂[t] for which C[U,U] has rank 2 and its radical has full support (equivalently the nonzero color classes induce a complete tripartite graph, with isolates allowed, and either all three classes nonempty or both of the two nonempty classes have size≥2). Then the exact rank-(d−2) count is
T₂ = A₂ + Σ_{R independent} ([d choose 2]_2 − m_R(2^(d−1)−1) + binom(m_R,2) − q_R).
Here [d choose 2]_2=(2^d−1)(2^(d−1)−1)/3.

Proof: In top branch R, rank-(d−2) fields are codimension-two subspaces, dual to 2-planes of normals avoiding the set of m_R distinct prime-label forms. Each label lies on 2^(d−1)−1 planes; each distinct pair determines one plane; three distinct labels in a plane exhaust it. Inclusion-exclusion gives the displayed term, with q_R the number of zero-sum triples. Compute these in the independent free module coordinates. On each free doubleton two labels differ by S_i=Σ_{j∈R} C_ij y_j, where y_j are independent rigid directions. They form a zero-sum triple with one rigid label iff exactly one neighbor belongs to R. On each free tripleton the three labels sum to S_i=y_i if i∈R and 0 otherwise, so exactly t−|R| of these internal triples occur. A singleton label on a free module cannot cancel its independent internal directions against labels from other modules; a pair within a free tripleton also has a nonzero internal component. Distinct rigid forms independent. These exhaust the triples.

Now classify other branches of candidate dimension at least d−2. Without rigid triples, deficit even, and the new deficit-two branches have rank C[U,U]=2. Their feasibility is precisely full radical support; each supplies exactly one field of rank d−2. With one rigid tripleton, deficit exactly two would require the inverse principal matrix plus parity diagonal to have rank one. Over F₂ a rank-one symmetric matrix with sole nonzero diagonal at that tripleton is its coordinate singleton projector. Invertible quotient implies the possible rigid y vectors are exactly the kernel of that principal matrix-plus-parity block (write S=B^{-1}y supported via y on R, then S_R=diag ε y_R); the tripleton coordinate is forced zero. Thus the branch is infeasible. Two or more rigid tripletons cost at least three. No other branch contributes. This is a second arithmetic derivative that also reads genuine rank-two induced conflicts beyond the independent-set layer.


## 5. Full mixed-module upgrade (arbitrary singular quotients)
The exact branch theorem actually holds for **all** rigid sets, not only doubletons. Keep V_R=E_R∩im B, a=dim V_R, m=|R|, but put
S_R(v,w)=β(v,w)+Σ_{i∈R}(n_i mod 2)v_i w_i,
s=rank S_R, Z_R=rad S_R.
Then
d0−d_R=Σ_{i∈R}(n_i−2)+2(m−a)+s,
and feasibility is exactly full coordinate support of Z_R on R.

Proof: the new rigid rows are e_i+ε_i B_i. Their linear combination for coefficients v∈E_R belongs to W=span B_F iff v∈im B and β(v+B diag(ε)v,w)=0 for all w∈V_R. This is precisely v∈Z_R. Thus rank K_R=r−a+m−dim Z_R. For a quotient XOR x, K_R x=0 says y=Bx supported in R and x_R=diag(ε)y_R. Given y∈V_R, a preimage x can be shifted by ker B to satisfy this exactly iff β(y,w)=Σ ε_i y_i w_i for all w∈V_R. Thus the rigid y image is exactly Z_R; independent pair perturbations give free labels. This single formula simultaneously captures quotient rank loss, module compression, parity twist, and feasibility. It is basis-independent and still works for any module sizes ≥2 and arbitrary symmetric B including singular B.

If B alternating, S_R(v,v)=sum of v_i over the odd-sized rigid modules. A singleton odd rigid mark therefore forces that coordinate identically zero on Z_R, making the branch impossible. More generally odd marks carry an actual even-parity restriction rather than an independent rank penalty. This extends the simultaneous peer's singleton-tripleton observation to all singular quotients.
