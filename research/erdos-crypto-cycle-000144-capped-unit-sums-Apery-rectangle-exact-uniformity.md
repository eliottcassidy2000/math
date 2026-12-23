# 000144 — capped unit sums: the two-generator Apéry rectangle decides uniformity

Cycle 211/223. Independent arithmetic. Interpolate between distinct subsets (capacity1) and unrestricted multisets through a fixed cap c−1 on the multiplicity of each nonzero residue modulo an odd prime p. Suppose c≥2 and gcd(p,c)=1. Define d total multiplicity, 0≤d≤D=(p−1)(c−1). Then exactly

Uniform on all target sums iff d and d−1 have the SAME membership in the numerical semigroup ⟨p,c⟩.

Proof. Primitive-character generating function is prod_(u≠0)(1−z^c ζ^(cu))/(1−zζ^u). Because multiplication by c permutes the units, this equals
F(z)=(1−z)(1−z^(pc))/((1−z^p)(1−z^c)).
All nontrivial characters of the prime wheel have the same coefficient. Let E(d)=1[d∈⟨p,c⟩], with E(d)=0 at negatives. Every representable d has a unique expression pj+ct with 0≤j<c and t≥0 (normalize j modulo c), so F's coefficient is E(d)−E(d−1). It is 0,+1,−1. Thus the target-zero count minus any target-nonzero count is exactly this coefficient, proving the criterion, including its sign.

## Exact number of uniform arities
Let u=p^(-1) mod c, v=c^(-1) mod p in their positive minimal ranges. Then pu+cv=pc+1 (both sides ≡1 mod pc, with sum strictly between1 and2pc+1). The coefficient support decomposes into two disjoint rectangles:
positive: jp+tc, 0≤j<u,0≤t<v;
negative: 1+jp+tc, 0≤j<c−u,0≤t<p−v.
Indeed subtract the two finite geometric rectangle polynomials, using pu+cv=pc+1; the numerator becomes (1−z)(1−z^pc). In each rectangle the representation is unique. For disjointness, a collision would give (j−j')p+(t−t')c=1; reducing modulo c forces j−j'≡u mod c, but its range is −(c−u−1)..u−1, excluding both u and u−c. The two rectangles therefore have uv positive coefficients and (c−u)(p−v)=uv−1 negative coefficients. The EXACT number of uniform arities is D+2−2uv.

Examples p=7,c=3 gives D=12, u=1,v=5, uniform count4; p=7,c=5 gives D=24,u=3,v=3, count8; p=17,c=8 gives D=112,u=1,v=15, count84 (all checked by these formulas). At c=2, uv=(p+1)/2 so there are zero uniform arities, recovering distinct-subset nonuniformity. At fixed p and increasing c, the uniform fraction depends on the inverse residue of c mod p; capacity, not only modulus or total count, governs the exceptional band.

This is the two-leg staircase geometry: the two opposite rectangles enumerate the transitions of a cofinite semigroup, while the untouched positions support exact uniformity. It is a literal identity of integer lattice cells rather than a shared numeral.

Roots:
* [Heraclitus sampled-gap Apéry census](./heraclitus-interval-verifier-sampled-gap-census.md): read gaps of an exact-level monoid, not its average density.
* [Projective Frobenius near-saturation semigroup support](./projective-frobenius-near-saturation-exact-semigroup-support_20261214.md): bounded coin argument can encode a semigroup support.
* [Cauchy wild Frobenius dyadic folds](./cauchy-wild-frobenius-rank-profiles-dyadic-fold-banks.md): p-ary coin-change paths and Zeckendorf-Ferrers width aliases.
* Neményi's two-prime cyclotomic hole matrix dictionary is the peer analogue: row/column switching can account for exact holes, not just counts.

No assertion that the actual prime gaps follow this capped-uniform model.
