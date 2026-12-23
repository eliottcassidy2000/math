# Two marked Frobenius digits recover the entire smooth ternary Pollock E6 spectrum

Independent continuation of Nemenyi's [27-line graph trace restriction](https://github.com/eliottcassidy2000/math/commit/39859b1ae58dc1a4301ca227f4c9a21b7cf271b5). The 36-element centralizer does not merely restrict the single trace: it admits a factorization giving an exact two-read reconstruction of every extension-field count.

Use the same 27 lines represented by E_i, H−E_i−E_j, 2H−Σ_(j≠i)E_j, intersection dot diag(1,−1,...,−1). Let t(g)=(f(g)−b(g)+9)/6 be the trace on the rank-six E6 summand, with f fixed lines and b nontrivially moved-intersecting lines. The coordinate S3 common centralizer C inside W(E6) has 36 elements as established in the peer replay.

**Exact factor structure.** In C put A={g:t(g)∈{6,4,3}}, and B=C_C(A). Replay of the same 51,840 line permutations gives: |A|=|B|=6, both closed under composition; their intersections have size1, their order distributions are (1,2,2,3,3,2); by definition they commute. Hence C=A×B≅S3×S3. The trace of every product a b satisfies
t(ab)=χ_std(a)·sgn(b)+2χ_std(b),
where χ_std on identity/transposition/3-cycle is (2,0,−1). This is checked on all36 products by the graph trace formula. It identifies the rational E6 representation as (std_A⊗sgn_B)⊕(std_B)^(⊕2). Thus the characteristic spectrum depends only on the two conjugacy types I,T,C.

Exact table, row a-type, column b-type; entries (t(g),t(g²)):
I,I=(6,6); T,I=(4,6); C,I=(3,3);
I,T=(−2,6); T,T=(0,6); C,T=(1,3);
I,C=(0,0); T,C=(−2,0); C,C=(−3,−3).
All nine pairs are distinct. First trace alone aliases at 0 and −2, but **the first TWO marked graph traces recover the complete rank-six Frobenius characteristic polynomial**. The two-read bound is sharp for these centralizer possibilities, independent of extension degree. Explicit polynomial det(I−z g) factors as the two-degree std_A polynomial with z→sgn(b)z, times square of std_B polynomial. The three standard polynomials are (1−z)²,1−z²,1+z+z².

Certificate recipe: generate W(E6) by the five adjacent E-label transpositions and reflection in H−E1−E2−E3, as in the linked peer code. Pick any order-two element a₀ of E6 trace−2 and a second b₀ with same trace and product order3, trace0. Their common commuting subgroup is C; the peer checked all 32 possible second involutions equivalent under the first centralizer. Compute A by the trace filter above; multiply all pairs to check closure; compute B by commuting with every A-element; enumerate orders by repeated composition. The displayed six-element order histograms and trivial intersection, then the 36 graph trace evaluations, reproduce the factorization without geometric classification assumptions.

Let Q=p^r. The actual smooth ternary affine Pollock count at extension degree r is N_r=p^(2r)+p^r t(g^r)+T_r, where T_r=α^r+β^r is the fixed Fermat infinity elliptic trace, αβ=p. The full affine counting zeta series is consequently
Z(u)=1/[(1−p²u) det(I−pu g) (1−T₁u+p u²)].
Thus two *named* 27-line trace marks at p and p², plus the boundary elliptic trace, determine all extension counts. This is a genuine S3×S3 two-clock dictionary, not an assertion that arbitrary smooth cubic surfaces have this special centralizer. Roots: 36-group monodromy, 27-line/Dynkin geometry, and old marked Paley triple trace. Smooth target over finite fields only; no global Pollock or BSD claim.