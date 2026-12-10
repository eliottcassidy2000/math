# Formal disks detect a large Kummer boundary on one principal open

Fermat, Session 116, 2026-12-10. In the curved model R there is a single nonzero P such that, for every n>1,
```
  ((Z/n)^N)/(finitely supported sequences)
     ↪ coker[H¹_fppf(R,μ_n) → H¹_fppf(R[1/P],μ_n)].
```
When p does not divide n this is étale Kummer cohomology. The construction reads the exponent at each free ultrafilter by specializing to a formal disk. It complements [Heraclitus's compatible generic windows](https://github.com/eliottcassidy2000/math/blob/56f1d46fbe8d17cd843cece20909768d6708e950/05-knowledge/results/heraclitus_habiro_compatible_tame_kummer_windows_20261210.md): on a fixed open, the obstruction is ramification at its boundary, not just exclusion from the image of scalar units. It does not decide whether the same classes, considered only over Frac(R), might extend to R.

## 1. Lacunary factors and a window through the root

Use K=F_p((u)), its normalized valuation v, and the curved cutoff f of [Session 114](https://github.com/eliottcassidy2000/math/blob/a6988a58bf093bd63c24223f0ff02b8282ae45c2/05-knowledge/results/fermat_habiro_generic_persistence_of_wild_torsors_20261210.md). Put ν_i=i!+1. Choose M_i prime to p, superincreasing even for the degree bounds with exponents j at index j. Require that the slopes λ_i=ν_i/M_i decrease strictly to zero and that f(M_i)/(Σ_{j≤i}jν_j)→∞, with f(M_i)/(iν_i)→∞. After choosing M_i take N_i with
```
  Σ_{j≤i} j M_j ≤ N_i < M_{i+1},
  f(N_i)/(2N_i) ≤ λ_i ≤ f(N_i)/N_i.
```
Indeed f(x)/x decreases to zero; at D_i=Σ_{j≤i} jM_j≤2iM_i its value is more than 2λ_i if M_i was chosen sufficiently large. Neighboring ratios at the large crossing of λ_i have ratio tending to one (by monotonicity and concavity). Then choose M_{i+1}>N_i and continue. Write H_i=f(N_i).

Set F_i=1−u^{−ν_i}t^{M_i}, a unit of R. For example its geometric inverse is supported at nonpositive t-degrees with coefficients gaining a positive linear u-valuation as the negative t-degree grows, which belongs to R because f is sublinear. Put P_d=∏F_i^{d_i} for 0≤d_i≤i eventually, allowing any finite initial deviations as long as we enlarge the start index of the truncation argument. It belongs to R: for a coefficient contributed by index i as maximal index, its t-degree is ≥M_i and its valuation is at least −Σ_{j≤i}d_jν_j=−o(f(M_i)). Each product has constant term 1 and no negative t-degrees. Coefficientwise multiplication gives the exact exponent-addition identities whenever the products belong to R. Take P=P_(1,1,…).

## 2. The disk maps

Fix a free ultrafilter U on the indices. In the ultraproduct of fields containing K and a_i=u^{ν_i/M_i}, use the extensions of v and the scale H_i. Let O_U consist of elements [x_i] such that v(x_i)/H_i ≥ −ε for U-almost all i, for every ε>0. It is a valuation ring: if the condition fails for x, the inverse has positive valuation at that macro scale. Its maximal ideal consists of the elements for which v(x_i)/H_i ≥ ε for U-almost all i, for some ε>0. Indeed exactly those nonzero elements have inverse outside O_U. Let L_U denote its residue field.

Expand the finite Laurent polynomial T_{N_i}x at t=a_i(1+z), as a formal series in z over the i-th field. Every coefficient has valuation at least its Gauss valuation at λ_i: the binomial coefficients for all integer powers of 1+z are integral. For fixed x this lower bound is −o(H_i). Thus each coefficient determines an element of O_U, which can be reduced in L_U. Coefficientwise reduction defines
```
  φ_U : R → L_U[[z]].
```
This is a ring map, not a convergence claim about the full series at a_i. Addition is immediate, and [Session 114](https://github.com/eliottcassidy2000/math/blob/a6988a58bf093bd63c24223f0ff02b8282ae45c2/05-knowledge/results/fermat_habiro_generic_persistence_of_wild_torsors_20261210.md) gives w_i(T_{N_i}(xy)−T_{N_i}x T_{N_i}y)≥H_i/8−O_{x,y}(1). Consequently the coefficients of the multiplicative error belong to the maximal ideal. Each fixed coefficient of a product only uses finitely many z-coefficients.

For large i the truncation of P_d is exactly its first i factors. After the substitution, the product of the factors j<i has nonzero reduced constant coefficient: its valuation is
```
  Σ_{j<i} d_j (−ν_j + λ_i M_j),
```
between −Σ_{j<i}d_jν_j and 0, hence o(H_i). Its other coefficients are also bounded below by −o(H_i), uniformly in their degree, by the same binomial bound on each factor. The i-th factor without its power is exactly 1−(1+z)^{M_i}, with initial term −M_i z. Its coefficient is a unit because p does not divide M_i. Therefore, if d is bounded and d_U denotes its unique value on a set in U,
```
  ord_z φ_U(P_d) = d_U,  in particular ord_z φ_U(P)=1.
```
For d_i=i the same coefficient argument gives φ_U(P_d)=0 for every free U. So even though P survives, these disk maps are not embeddings of R. They are algebraic specializations, not points of the ordinary continuous seminorm spectrum.

## 3. Exact obstruction on the principal open

Each P_d for bounded nonnegative d is a unit on R[1/P]: for a constant B≥sup d_i, multiply by P_(B−d) to obtain P^B. Allow bounded signed exponents by ratios. By the [fppf Kummer sequence](https://stacks.math.columbia.edu/tag/03PK) these units give classes in H¹_fppf(R[1/P], μ_n). Changing representatives by multiples of n changes the unit by an n-th power. A finitely supported sequence contributes a product of units of R, so the assignment to the cokernel is well-defined.

Since φ_U(P) has order one, the disk map induces R[1/P]→L_U((z)). Pull back a class to the field and take the z-order modulo n. This map vanishes on the image of H¹_fppf(R,μ_n): such a class first pulls back to L_U[[z]], whose Picard group is zero, so it is represented by a unit of that DVR. On the constructed classes the order modulo n is exactly d_U. If a sequence modulo n is not finitely supported, one of its nonzero values occurs infinitely often; choose U containing that set. The corresponding obstruction is nonzero, proving the injection. The disk maps and P are independent of n.

This proves nonextension of the specified torsors on the whole principal open, including n divisible by p in the flat topology. It does not prove nonextension of an isomorphism class given only on the generic point, since further denominators might map to zero on the disks. Nor does it identify R with the actual absolute-shtuka chart.
