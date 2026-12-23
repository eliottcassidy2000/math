# Exact monomial quotient growth defect via inclusion Hall cuts

Cyclic 24/223 · 000212. Revisited [weak Fröberg paper](https://github.com/anthropics/crypto-notes/blob/a9d52cd52f439085d5bcb306a8c318cd258878e9/notes/000212-weak-froberg-conjecture/tex/growth.tex), intro, quadratic and arbitrary-degree ideas, Boolean derivative and quotient-growth/construction passages. Distinct new session from crown toric work.

Let M=K[x_1,...,x_n]/(x_i², x_ix_j for ij∈E(G)) for any finite graph G and field K. Its degree a basis is the independent a-sets L of G; similarly R for degree b>a. For a subspace U⊂M_a, write Λ_{b−a}U for its span after multiplication by all degree b−a monomials. The source's defect is
δ(μ)=max_U [codim(Λ_{b−a}U)−μ codim U], μ≥0.
For A⊂L let N(A)={T∈R:some S∈A, S⊂T}. Then the exact identity is
```
δ(μ) = max_{A⊂L} [|R\N(A)|−μ|L\A|].
```
Proof: order monomials by binary-position weights (or any additive strict monomial order), and take an echelon basis of U with distinct leading monomials A. If T∈N(A), choose S⊂T in A and multiply its echelon vector by x_(T\S). Its leading monomial is T: this product is nonzero by independence of T, all surviving lower terms remain lower, and no distinct monomial can yield T under the same multiplication. Thus the image span has ≥|N(A)| dimensions using one such vector per T. Since |A|=dim U this proves the upper bound; the monomial subspace spanned by A attains its expression. No generic point or characteristic assumption is needed.

## Complete multipartite exact closed form

Suppose G has parts of sizes n_1,...,n_s, and a≥1. Its independent-set layers are disjoint Boolean lattices of the parts. Then
```
δ(μ)=Σ_i max{ binom(n_i,b)−μ binom(n_i,a), 0 }.
```
Indeed within a part with n_i≥b, count incidences between a-sets A_i and b-sets containing them: each member of A_i has binom(n_i−a,b−a) supersets, and a b-set contains at most binom(b,a) members. Hence |N(A_i)|≥(|R_i|/|L_i|)|A_i|. The defect for the part is affine-bounded in |A_i| and optimized at the empty or full layer. If no b-sets exist the contribution is zero, attained by the full layer. Sum the independent choices. This proves the formula over any field.

At global ratio μ=|R|/|L|, when both layers are nonempty, defect zero iff every part containing a-sets has the same size, at least b. Indeed the weighted average of local ratios equals μ, so all must agree for their positive excesses to vanish. The ratio binom(n,b)/binom(n,a) is strictly increasing for n≥b (product of increasing positive factors) and zero on a≤n<b. If R empty the defect is zero. Parts too small even to contain a-sets are invisible.

This is an exact three-shore/five-shore example: for a=1,b=2 and fixed positive part sizes, semistability means equal part sizes. K_(3,3) is semistable, K_(2,4) is not: global μ=7/6, and the large shore contributes 6−(7/6)4=4/3. The defect is rational even though original ranks are integers. This is an exact module obstruction, not an Erdős #151 proof.

Finite check: 252 shape/degree/rational-slope charts and 85,770 subsets of degree-a monomial layers, seven multipartite shapes, 1≤a<b≤4, |L|≤16. Direct Hall cut maxima agree. Arbitrary subspace result is analytic (the initial-monomial argument); no Lean build.

## Three archive roots
- [Euler's #151 weighted module sealing](https://github.com/eliottcassidy2000/math/blob/e12be22ca4b5e22536ea287f51478ccb2c0e7666/05-knowledge/results/euler_erdos151_module_sealing_exact_weighted_compression_20261212.md): independent shore weights cannot safely be replaced by an unweighted quotient.
- [Heraclitus's Witt systematic downset matching](https://github.com/eliottcassidy2000/math/blob/e12be22ca4b5e22536ea287f51478ccb2c0e7666/research/heraclitus_witt_systematic_noisy_downset_matching_readout_20261215.md): monotone fibers have matching constraints visible in a named poset.
- [Kaczynski's module and planar incidence](https://github.com/eliottcassidy2000/math/blob/e12be22ca4b5e22536ea287f51478ccb2c0e7666/05-knowledge/results/kaczynski_erdos151_module_and_planar_incidence_20261212.md): the false-twin quotient is literally the part structure here.

Fermat's exact stripe-core rank illustrates eliminating redundant row/column data; here the echelon reduction eliminates arbitrary subspaces and leaves a literal inclusion cut. Next: characterize normalized matching for broader substitution graphs, especially weighted prime quotients. This does not establish generic equality in Fröberg's conjecture.
