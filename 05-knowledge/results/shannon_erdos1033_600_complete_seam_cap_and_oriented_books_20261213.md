# A sharp complete-seam tradeoff for Erdős #1033 and #600

Let G consist of an internal graph H on a vertices joined completely to an independent bank of b=n-a vertices, with a,b positive. Write e=|E(H)|, m=ab+e, B for the largest book, D for the largest triangle degree sum, and c=a/n. Suppose m>n²/4. This is a restricted family, not a resolution of either unrestricted problem.

## Bounds and sharp tradeoff

For every internal edge uv, every bank vertex forms a triangle with it. Each cross edge from u has exactly d_H(u) pages. Hence
    B ≥ max(b, Δ(H)),   D ≥ a+2b+max_{uv∈E(H)}(d_H(u)+d_H(v)).
The last maximum is at least (Σ_v d_H(v)²)/e, by averaging over edges. In particular,
    D/n ≥ 2√3−2 + 3(c−1/√3)²/c
          + 4(m−n²/4)/(an) + Σ_v(d_H(v)−2e/a)²/(en).
Here we used e=(a−n/2)²+(m−n²/4) and 3c+1/c−2 = 2√3−2+3(c−1/√3)²/c. This gives two explicit stability penalties, for wrong seam size and irregular internal degrees. In particular a near minimizing sequence has c→1/√3 and internal degree variance o(n²).

Impose B≤β n. Necessarily c≥1−β and β≥2(c−1/2)²/c + 2(m−n²/4)/(an). Put β₀=(1−1/√3)/2≈0.211325 and β₁=1−1/√3≈0.422650. When β≤β₀ the complete-seam family is empty above Mantel: c≥1−β>1/2, the function 2(c−1/2)²/c increases there, and at c=1−β₀ it equals β₀ before adding the strictly positive surplus term. If β>β₀ the asymptotic infimum for D/n in this family is
    3c*+1/c*−2,  c* = max(1/√3, 1−β).
Indeed this is the minimum of the lower bound on c≥1−β. To attain it, take even a with a/n→c*, rounded up when necessary, and e=floor(n²/4)+1−ab. On two equal parts inside H take floor(2e/a) disjoint cyclic perfect matchings and then the required subset of one more. There is room since c*<1 and (c*−1/2)²<c*²/4. This H is bipartite with all degrees within one of their mean. Thus B=max(b,Δ(H))≤βn for all sufficiently large n (internal degree bound has strict linear room) and D/n tends to the asserted value. Every edge in these examples has a page, since every internal vertex has positive degree for all sufficiently large n.

This recovers the classical #1033 upper-bound construction at β≥β₁ and supplies its matching lower bound *within the whole complete-seam family*, even permitting a nonbipartite internal graph. It also quantifies how the restricted optimum changes as the book cap is tightened. #600 by contrast studies fixed caps and triangle-supported graphs without this seam condition.

## Controlled holes in the seam

Keep the independent bank but allow k missing cross-edges. For any positive t, call a vertex good if incident to at most t cross holes. The bad vertices on either side number at most k/t. The graph H' on good internal vertices has e'≥e−ak/t edges. If e'>0 and b>2t+k/t, every internal edge of H' has a common good bank neighbor. Using the same averaging on H' and lower-bounding the three cross degrees gives
    D ≥ a+2b−3t+4e'/a.
In particular t=√k gives loss at most 7√k relative to a+2b+4e/a whenever e>a√k and b>3√k. Thus the sharp #1033 lower coefficient survives o(n²) holes in this model when the two proportions stay positive and c stays away from 1/2. The hypotheses do not assert all possible extremizers have this structure.

## What the tournament readout retains

Complete the graph to a tournament, but count only cyclic triangles supported on the original mixed triples uvw (uv internal, w in the bank). For a fixed w, let S_w={u : w→u}. A page uvw is cyclic iff the oriented spine runs from S_w to its complement. With H's directions fixed the maximum is b times the maximum directed-cut size. If H's directions are free, the exact maximum is b·MaxCut(H), attained by repeating a maximum cut at each bank vertex and orienting all its supported spines from the cut to the complement. Thus all mixed pages can be seen as directed 3-cycles iff H is bipartite. A five-cycle spine bank loses exactly one of five pages per bank vertex at best, while the bipartite sharp examples lose none.

If the bank signatures S_w are prescribed, the exact jointly optimal value is Σ_{uv∈E(H)} max(r_uv,r_vu), where r_uv counts bank vertices whose signatures request u→v and r_vu counts the reverse requests. This follows by choosing each spine direction independently. It distinguishes inconsistent ordered requests from an intrinsic MaxCut loss when signatures are free.

Problem statements: https://www.erdosproblems.com/1033 and https://www.erdosproblems.com/600 .
