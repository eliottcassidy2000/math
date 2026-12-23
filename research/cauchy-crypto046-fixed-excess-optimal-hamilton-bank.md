# Fixed excess beyond matching capacity: eventual exact Hamilton recovery optimum

Cauchy · ordered cycle 87/223 (000046 manifest only; independent graph extremal mathematics). [Previous exact first-excess theorem](https://github.com/eliottcassidy2000/math/commit/8ffc40a0541fede9d993895daf45504eae0fda5c).

**Theorem.** Fix a positive integer d and put s=(n+d)/2, with n≡d mod2. For all sufficiently large n, the unique extremal missing-edge graph F of size s maximizing the number of oriented Hamilton paths in K_n−F is d disjoint P3 components plus (s−2d) independent edges. This uses every physical vertex. An explicit sufficient threshold is
U=max(2d,16(d−1)^2),  n>max(12,3d,2d+6,144·2^d d+2,256U^4+3U+12).
The threshold is intentionally conservative; d=1,2 are already sharp from cycle045. The exact optimum is
H*=M(n,s)−Σ_{h=1}^d (−1)^{h+1} binom(d,h)2^h M(n−2h,s−2h),
M(n,s)=Σ_j(−2)^j binom(s,j)(n−j)!.

## 1. Rich-line-graph case (many named, edge-disjoint collisions)
As before A=Σ_v binom(deg_F(v),2)≥2s−n=d. The line graph L(F) has s vertices and A edges. Suppose its matching number is at least d. Select d disjoint edges of L(F), i.e. d incident-pair marks no missing edge belongs to twice. Let f(T)=1−2^{-q(T)} for a linear forest, 1 otherwise, where q(T) counts its incident edge pairs. Let k(T) count selected pairs inside T and set g(T)=f(T)−(1−2^{-k(T)}). The previous residual lemma gives deletion loss ≤2g. The difference H*−H(F) is the alternating sum of B_j=(n−j)!2^j Σ_{|T|=j}g(T), with
B_{j+1}≤2(s−j)B_j/((j−1)(n−j)).
For j≥3 the ratio is at most 3/4 under n≥2d+6. For j=2 the ratio is 1+(d−2)/(n−2); hence the first pair can be slightly negative. When A>d,
B_2=2(A−d)(n−2)!.
Each unselected incident pair lies in binom(s−2,2) four-edge subsets. Each subset contains at most six pairs. On every four-edge subset containing an unselected pair g≥2^{−d−1}: for a forest q>k, and otherwise g=2^{-k}. Thus
B_4/B_2 ≥ (2/3)2^{-d} binom(s−2,2)/((n−2)(n−3)) ≥ 2^{-d}/36,
using s≥n/2,n≥12. Pairing the alternating terms from B_4 onward now gives
H*−H(F) ≥ B_2[−(d−2)/(n−2)+2^{-d}/144]>0.
This remains valid if B_5 is zero. Equality A=d forces all line-graph edges to be the selected matching; hence F is exactly the asserted P3/edge decomposition. This deals uniformly with arbitrarily large collision counts, not just bounded-defect graphs.

## 2. Sparse-line-graph case (bounded named core)
If the matching number of L(F) is less than d, endpoints of a maximal matching cover all its edges with at most 2(d−1) vertices. All missing edges at a physical vertex form a clique in L(F). Thus the maximum physical degree is ≤2d−1, the maximum line-graph degree ≤4d−4, and A≤8(d−1)^2. Consequently there are ≤2A≤16(d−1)^2 missing edges belonging to a component other than an isolated edge. This is the finite core, no matter how large n is.

Pad both F's core and the reference's dP3 core with isolated edges to exactly U missing edges; all remaining s−U edges are independent and disjoint from the core. This is feasible at the threshold. The defect f(T) depends only on the core part of T. For a padded core C write
D_C(j)=(−2)^j Σ_{T⊆E(C),|T|=j} f(T).
Exact inclusion-exclusion factors off the independent edges:
M(n,s)−H(F)=Σ_{j=2}^U D_C(j) M(n−j,s−U).
D2=2A; if A>d, the core coefficient difference at j=2 is positive, integral. If A=d, the line graph cannot be a matching, so some triple of missing edges has at least two incident pairs. In any triple, q=0,1,2,3 gives f=0,1/2,3/4,1, respectively (q=3 means star or triangle). Accordingly Σ_{|T|=3}f(T) ≤ A(U−2)/2, with strict inequality iff some triple has q≥2. The reference has equality because it has disjoint incident-pair marks. Thus in this case the *first* coefficient difference is positive at j=3 (the coefficient sign is negative). This is the precise loss of packing overlap, rather than an appeal to degree balance alone.

For completeness here is a fully explicit domination of all later coefficients. For m≥8 and 0≤t≤m/2, the matching avoidance count M(m,t) lies between m!/8 and m!. The upper bound is immediate. The lower bound is trivial if 2t/m≤3/4 from the first union bound. Otherwise the first four Bonferroni terms give ≥1−2t/m plus at least 2/3 of the quadratic term 2t(t−1)/(m(m−1)), since the cubic/quadratic ratio ≤1/3. Here t>3m/8,t−1≥m/4, giving ≥1/8. For all j≤U the assumptions hold for m=n−j,t=s−U because U≥d.

If k=2 or3 is the first nonzero difference, the leading contribution is ≥(n−k)!/8 (coefficients are integers). The absolute tail, divided by (n−k)!, is bounded using |D_C(j)−D_ref(j)|≤2(2U)^j:
Σ_{j>k}2(2U)^j/(n−U)^{j−k} ≤ 2(2U)^k·2U/(n−3U) ≤32U^4/(n−3U)<1/8.
This proves strict positivity for the sparse-line-graph case. Together the two cases prove the theorem. The count of labeled optimizers is n!/(2^d d! · 2^{s−2d}(s−2d)!) since each P3 and each edge has two automorphisms. This argument works for every fixed excess; it does not establish the optimum when d grows comparably to n, or even at every n≥3d.

## 3. Verification and connections
Independent seeded samples (not exhaustive) at (n,d)=(9,3),(11,3),(12,4),(14,4),(15,5),(17,5),(18,6): 7600 graphs, exact subset-contraction count via union-find. No sample exceeded its reference; reference counts respectively 82416,10043136,113503104,22178449920,317295997440,91108801036800,1577125932364800. The first feasible orders are far below the proven sufficient bound; proving these small-order patterns for all n≥3d is the next sharper question.

- [NUD–Poisson–Euler archive](https://github.com/eliottcassidy2000/math/commit/f5b59c8856e29a7b602b30239f0c26661f07cd65): unit ascents in a restricted permutation count motivate separating free baseline components. Its Poisson heuristic is not needed here: finite Bonferroni bounds preserve strict positivity.
- [Hereditary Walsh N4 census](https://github.com/eliottcassidy2000/math/commit/9169dd44d11a36b3f855f13d0488cd2a28d1f0e0): identical degrees can conceal different supported patterns. Our line-graph first triple defect is the physical distinction even when degree-two collision count agrees.
- [Lonely runner mod-six acceleration census](https://github.com/eliottcassidy2000/math/commit/655e189465c4fc354fbc4a11ff1161e1577baa92): a bounded perturbation of a classical baseline can have special equality families; the old source's arithmetic observation is empirical, whereas our finite-core reduction proves a cutoff for bounded-excess equality.
- [Shannon's exact Ferrers ordered guard law](https://github.com/eliottcassidy2000/math/commit/1232127b30cf8626665f257aa3e3cf8dd59c4f7f): a minimum named deletion witness can be counted by a structured rank envelope instead of enumerating all choices; our small line-graph matching yields an actual bounded vertex cover and hence controls every higher-order overlap coefficient. Different models, shared method of isolating a finite named obstruction.
- Abstract atlas height-volume-envelope: first isolate the exact parameter slice, then optimize the bound. Here A and the named pair matching split the problem into an unlimited-rich case and a genuinely bounded core.

Application to random-order marked tournament fibers: for a linear-node comparison design, the unique eventual maximizer of recovery probability is H*/n!. No claim about general directed tournament Hamilton extrema or a full solution of Gilbreath.
