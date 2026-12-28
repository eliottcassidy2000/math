# Uniform first Wick shell for all support cutoffs, including the full Hamilton count

Let J_K be the weighted actual odd-cycle packing polynomial at fugacity 2 restricted to at most K occupied vertices on an independent fair labeled tournament with n sites. For every sequence 6≤K≤n, the orthogonal variance after subtracting mean, the exact outgoing-wedge component, and the exact connected four-edge-path component is asymptotically its disjoint-wedge-pair variance, with relative omitted mass O(1/n). This includes K=n, i.e. the full Hamilton count. The standardized residual converges to (G²−1)/√2, where G is the same standard Gaussian as in the normalized wedge coordinate, and independent of the four-path limit. No exact-score conditional CLT is claimed.

## Exact coefficient input and uniform bound
Use the [even-path forest contraction](https://github.com/eliottcassidy2000/each-problem/commit/a8502927cd4476a812ce765ac0e190935ccea6a5). Surviving supports are disjoint paths, each of positive even edge length. For e total edges, r components, v=e+r,
a_(e,r)=Σ_{k=v}^K binom(n−v,k−v) 2^(r−k) A(k−e,k−v),
where A(q,w) is the weighted odd-permutation count with w forbidden fixed points and weight 2 per cycle. The argument does not approximate the coefficient by its leading k=K term. Let (n)_v denote falling factorial; S=Σ_{k=0}^K 2(n)_k/2^k (this is an upper normalization, not the expectation). Because A(q,w)≤2q!, binom(n−v,k−v)=binom(n,k)(k)_v/(n)_v, and (k)_v(k−e)!/k!=(k−e)_r,
a_(e,r)≤2^r S K^r/(n)_v.

The top summand s_K=2(n)_K/2^K is at least exp(−2) S, since s_(K−h)/s_K≤2^h/h! for all h≤K. For e=4,r=2, q=K−4≥2. A(q,q−2)≥c·2q! with absolute c>0: for q≥6, monotonicity in the number of forbidden fixed points gives A(q,q−2)≥A(q,q); weight-two odd-permutation count is B(j)=2j! for j≥1; inclusion-exclusion truncated after five terms gives A(q,q)≥2q!Σ_{i=0}^5 (−2)^i/i!=2q!/15. For q=2…5, at least one admissible odd permutation exists: if q odd use a q-cycle; if even use a (q−1)-cycle and a marked fixed atom (q=2 uses both marked fixed atoms). Thus c may be made smaller uniformly. Since (K−4)_2≥K²/18 for K≥6,
a_(4,2)≥c' S K²/(n)_6.
These inequalities hold even K very near n.

## Orthogonal counting
Number of distinct supports of type (e,r) is
M_(e,r)=(n)_(e+r) binom(e/2−1,r−1)/(2^r r!).
Choose the ordered composition of e/2 into r positive lengths, then order the vertices and divide by each component reversal and the component permutation. The direction-sign convention for even paths is independent of traversal reversal up to the fixed lex edge coordinates. In particular M_(4,2)=(n)_6/8. By exact Walsh orthogonality its variance V_(4,2)=M_(4,2) a_(4,2)^2≥c'' S²K⁴/(n)_6.

No other supports remain on e≤4 after the stated projections. For e≥6, the upper ratio of the (e,r) variance to V_(4,2) is bounded by
C · 2^r binom(e/2−1,r−1)/r! · K^(2r−4) (n)_6/(n)_(e+r).
For v≤n, (n−6)_(v−6)≥((n−6)/exp(1))^(v−6) by decreasing geometric means and m!≥(m/exp(1))^m. Take n≥12. The combinatorial factors are bounded by C_0^e including the reciprocal factorial. Thus if r≥2, K≤n implies ratio ≤C_1^e n^(2−e+r)≤C_1^e n^(2−e/2). If r=1 it is ≤C_1^e K^−2 n^(5−e). Summing the geometric upper bounds over even e≥6 and r≤e/2 (absorb count r into C_1^e) gives O(1/n), independent of K. Hence all higher supports combined have o(1) relative L² norm squared.

## Exact fluctuation normalization
Let Z₂=U₂/√((n)_3/2), Z₄=U₄/√((n)_5/2), using signed path sums. Connected-motif joint CLT gives independent standard normals G₂,G₄. The [disjoint Wick theorem](https://github.com/eliottcassidy2000/each-problem/commit/b2a2ca93edd26c73b0e944ed5668328b6c761ed8) gives V₂₂/√((n)_6/8)→(G₂²−1)/√2, jointly with Z₂,Z₄. Orthogonal remainder bound transfers this to the standardized J_K residual, precisely:
(J_K−EJ_K−a_(2,1)U₂−a_(4,1)U₄)/(a_(4,2)√((n)_6/8)) ⇒ (G₂²−1)/√2.
For the unstandardized centered chi-square use denominator a_(4,2)√((n)_6/16). Both subtractions use the exact coefficients at the actual K, not merely fixed-K asymptotic approximations.

## Typed bridges
[Walsh forest condensation](https://github.com/eliottcassidy2000/math/blob/69348cfee340591a5e0c1dfc9a14dfa448c1d635/research/nemenyi-high-walsh-forest-condensation-asymptotic.md) keeps active vertices and shape separate; [March physical packing](https://github.com/eliottcassidy2000/math/blob/46fc62909aa3de7229ae18e9116c0818e3ee8fa7/05-knowledge/results/omega_packing_synthesis.md) retains actual cycles, and [seven-cycle support defect](https://github.com/eliottcassidy2000/math/commit/6756dacae59d1d045dadff0fc3f003267098b8e3) has a different first residual because it subtracts the indicator of strong support. Here the crucial uniformity is in the contraction times falling factorial ratio, not a truncation at fixed support size.
