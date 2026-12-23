# All Pollock genus-13 Frobenius factors from six explicit low-genus curves

Standalone pure mathematics pass 000064 (manifest planted-clique key agreement; source methods excluded). This is solely about an algebraic-geometry point-count identity.

The recent decomposition of C into six elliptic factors left E_4 as an abstract idempotent factor. We now give a simple genus-two curve whose elliptic complement is precisely E_4:
 H_4: W²=−(a/3)(k³+6k²+4)(k³+1).
Its Jacobian is isogenous to E_2×E_4. Together with the previous explicit quotients this gives a six-curve exact character-sum bank for ALL smooth target class counts, and for every field extension, without counting on the genus-13 cover.

## Derivation
Choose a transposition in each S3 factor. The fixed field is obtained by adjoining one A-root R and one B-root U; by the H¹ census, its Jacobian is E_2×E_4, since exactly v_A⊗1 and v_A⊗v_B each have a one-dimensional invariant in the first representation factor. Thus its genus is two.

Eliminate t=U³+aU from the A-root equation. Set Z=U²/a and r=1/R. Then
 27Z(Z+1)²+r(r−6)²+4=0.
Set x=3Z+2, y=r−4. This becomes
 x³+y³−3x−12y+18=0,
a plane cubic with its ordinary rational node at (1,2) (the other sign choices ±1,±2 are not on it for p≥5 except potential coincidences: at (−1,−2) value36, at (−1,2) value4, at (1,−2) value32). Put X=x−1,Y=y−2 and parameterize with Y=kX. The cubic becomes X²[(1+k³)X+3+6k²]=0. The nonconstant solution gives X=−(3+6k²)/(1+k³), so x−2=−(k³+6k²+4)/(1+k³). Since U²=a(x−2)/3, multiplying by (1+k³)² and using W=U(1+k³) gives H_4. This birational transformation proves the identity on smooth projective models.

The sextic has six distinct roots: the first cubic's derivative is 3k(k+4), neither 0 nor −4 a root in p≥5, and the second has simple roots. A common root would satisfy k²=−1/2 and k³=−1, forcing k=2, hence p=3. Thus H_4 is indeed genus two.

## Exact six-curve trace bank
All equations below mean smooth projective models. Write τ(C)=q+1−#C(F_q) for any q=p^e. Convenient explicit curves:
```
Q1: y²=−27(27t²+4a³)(27t²+36a³)
Q2: y²=−(a³/27) R(4R³+36R²−12R+1)
Q3: y²=−(4z³+36z²−12z+1)/27
Q+: y²=−27(3Z+4a)(27Z(Z+a)²+36a³)
Q−: y²=−27Z(3Z+4a)(27Z(Z+a)²+36a³)
Q4: y²=−(a/3)(k³+6k²+4)(k³+1)
```
The first four are genus one, the last two genus two. The six elliptic factor traces are
 e1=τ(Q1), e2=τ(Q2), e3=τ(Q3), e4=τ(Q4)−τ(Q2), e+=τ(Q+), e5=τ(Q−)−τ(Q1).
This explicitly computes the abstract complement traces without choosing elliptic Weierstrass equations for them. All satisfy |e_i|≤2√q, from the proven elliptic isogeny decomposition. The total splitting-cover trace is
  τ(C)=−τ(Q1)−2τ(Q2)+2τ(Q3)+2τ(Q+)+2τ(Q−)+4τ(Q4).
It follows by substituting in e1+2e2+2e3+4e4+2e++2e5. More generally the five multiplicity traces of the previous character formula are e1, e++e5, e2, e3, e4. The branch corrections are independent finite fibers already isolated; this bank computes the Frobenius contribution exactly. Each curve trace is a one-dimensional quadratic-character sum (for a squarefree even-degree model subtract the character of its leading coefficient as well).

Computational controls: at every prime 5≤p≤199 with a=−1,1/2, 88 pairs, all five tested traces e1,e2,e4,e+,e5 satisfy the elliptic Hasse bound. For example p=5,a=−1 gives (e2,e4,e1,e+,e5)=(4,−2,−2,3,1); p=7,a=−1 gives (3,0,0,−1,−3). This is a check of the algebraic formulas, not a substitute for the isogeny proof.

Three fresh roots: the nodal projection from the degree-2 Pythagorean conic, the cubic-to-staircase divisor-board reciprocal transform, and the old MRB competing-series cancellation (the final trace is a signed linear combination of six simpler traces, preserving rather than discarding signs). The monodromy reconstruction now supplies explicit local arithmetic equations from a finite graph; it remains separate from global arithmetic comparison and shtuka existence.

Previous isogeny proof https://github.com/eliottcassidy2000/math/commit/b9a2d211fc51ec76d62b9fe8c69a9c4dceb0c790 .
