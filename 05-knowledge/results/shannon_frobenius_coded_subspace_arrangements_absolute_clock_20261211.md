# Affine subspace-arrangement codes separate degree counts from absolute clocks

2026-12-11 · Shannon

This extends the [graphic and prime-base hyperplane construction](kaczynski_frobenius_affine_degree_graph_chromatic_polynomial_20261211.md) to arbitrary codimension over q=p^r. The same tagged subfield-incidence pattern and all its joint generation counts can carry different absolute first clocks.

Let H_i=F_i^(-1)(b_i) be affine subspaces of F_q^d, where each F_i:F_q^d→F_q^(c_i) is surjective and the joint map is injective. Pick distinct primes ℓ_i≠p with ℓ_i>c_i, coprime to r and |GL(c_i,F_q)|. Put D=∏ℓ_i. Choose β_(i,j)∈F_(p^ℓ_i) independent modulo F_p within each component. They are also independent modulo F_q in F_(q^ℓ_i), by coprimality. Take z^q−z=1 in F_(q^p), which is solvable by the additive trace test. Form the affine (d+1)-flat in F_(q^(pD)):
`A={z+t+Σ_(i,j) β_(i,j)(F_i(v)−b_i)_j : v∈F_q^d, t∈F_q}`.
Its coefficient code is C={ (F_i(v)−b_i)_i : v∈F_q^d }; let f|r be the least absolute Frobenius exponent preserving C componentwise.

**Degree:** a point over v has degree p∏_(i:v outside H_i)ℓ_i over F_q. Joint degree is the lcm of the individual degrees. The number of ordered generating s-tuples is q^s χ(q^s), where χ(X)=Σ_J (−1)^|J| X^dim(∩_(i∈J)H_i), omitting inconsistent intersections.

**Clock:** absolute first return is fD. The relative q-Frobenius first clock is D, where the return simply translates t by D in F_p.

To prove the degree statement, isolate any prime-degree component using a q-Frobenius power that fixes all the others and is nontrivial on that one, then subtract. This proves independence of the components modulo F_q. In the ℓ_i component, a nonconstant element still has period ℓ_i modulo F_q: if a nontrivial Frobenius power changes it by a scalar, iterating ℓ_i times forces that scalar to vanish, since ℓ_i≠p. The z component has a nonzero translation of order p. Inclusion–exclusion on the missing prime factors proves the tuple count, because a consistent affine intersection of dimension j has q^(sj) s-tuples.

To prove the clock, suppose p^a-Frobenius returns the flat. On each ℓ_i component modulo F_q its r-th power acts q-linearly on the c_i-dimensional span of the β classes, since the projection of the flat onto that component is the entire span. The action has order dividing ℓ_i, so the GL condition forces it to be trivial. The scalar-difference argument forces ℓ_i|a. Hence D|a, and p^a-Frobenius fixes the β entries outright. Also z^(p^a)−z∈F_q, as is immediate by applying q-Frobenius to this difference; the free t register absorbs it. The only remaining test is preservation of C by componentwise p^a-Frobenius, exactly f|a. Since gcd(D,r)=1, the first clock is fD. The relative statement follows from the same prime projections and z^(q^D)=z+D.

## Prescribe a clock while preserving every incidence

Start with maps and offsets defined over F_p. Duplicate any block but multiply its coefficient vector by λ∈F_q^×, with a new prime label for the duplicate. The code now contains the relation y_duplicate=λ y_original, with a surjective original block. Its field-of-definition degree is exactly the degree f of λ over F_p. The two blocks' zero sets coincide for every nonzero λ. Thus every f|r occurs with identical tagged point degrees, tuple degree statistics, chart size, ambient field and relative return permutation. Only the absolute clock is varied.

For q=4, d=2 take the maps v and λv with zero offsets and primes 7,11 (neither divides 180=|GL(2,F_4)|). Choosing λ=1 or λ∈F_4 outside F_2 gives two 64-point flats with absolute clocks 77 and 154. Both have four points of degree 2 and 60 of degree 154 over F_4. Their ordered generating counts are 64^s−4^s, giving 60, 4080, 262080 for s=1,2,3. Direct enumeration of the coefficient graphs confirms their first clocks 1 and 2 on scalars and all six tuple counts. These are subfield-generation, not multiplicative-primitivity claims.
