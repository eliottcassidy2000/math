# 046: Exact cycle-code constraints and fair limit for named reciprocal sign differences

Scope: [000046-code-equivalence-search-to-decision](https://github.com/anthropics/crypto-notes/tree/a9d52cd52f439085d5bcb306a8c318cd258878e9/notes/000046-code-equivalence-search-to-decision) is cryptographic; manifest only inspected. Independent graph harmonic analysis and Artin-Schreier geometry, continuing [045](https://github.com/eliottcassidy2000/math/commit/173fae186726f1cec8fe46973ad17b55dc38da97).

Let G be any finite simple graph with m vertices marked by distinct elements a_v of F_q (q power of two). Sample x uniformly outside the m marked poles. Put X_v=(-1)^Tr(1/(x+a_v)) and E_uv=X_uX_v for each edge. Let U_G denote uniform distribution on binary edge cuts (the image of vertex signs under edge differences), with 2^{m-c} elements, c=#connected components. Then the edge sign distribution is supported EXACTLY INSIDE the cut code: every cycle product is +1. Its distance to uniform on that code has the bound
TV ≤ (1/2) sqrt{ Σ_{j≥2} b_j [ (2(j−1)√q+m−j+1)/(q−m) ]² },
where b_j=[z^j] ∏_{components C} ((1+z)^{|C|}+(1-z)^{|C|})/2.
As before cap bound by1. This converges for each fixed graph, but the independent-edge model is wrong on every cycle regardless of q.

## Proof
The map from signs on vertices to signs on edges has kernel of componentwise constants, so the dual group of its image is exactly the even-per-component subsets of vertices. Explicitly every edge Fourier character is a product over its selected edge set; the vertex subset obtained is the vertices with odd degree in that edge set. Such boundary subsets are precisely the even-per-component sets (construct by paths in spanning trees); edge-character aliases correspond to cycles and are not counted repeatedly. The weight enumerator b_j follows by independent even-subset choices per component.
For each nonempty boundary of size j the Fourier bias is the named reciprocal-sign moment from 045, with m excluded poles instead of r. That proof by the genus j−1 Artin-Schreier curve works for arbitrary distinct poles. Apply Parseval on the cut group to get the stated inequality. If the TV bound is smaller than 2^{-(m-c)}, every cut codeword occurs, so exact support equality holds eventually for fixed graph.

The independent fair EDGES distribution on the entire 2^{|E|} cube has TV distance exactly 1−2^{m-c-|E|} from uniform on the cut code. Therefore the actual edge law approaches fair independent edges iff the graph is a forest; for a triangle it tends to distance1/2, and for K4 it tends to7/8. This is an exact named topological obstruction that no number of field samples eliminates.

## Examples
For K4 the dual cut-group weights are b0=1,b2=6,b4=1; leading bound sqrt(6+9)/sqrt(q)=sqrt(15/q), not the generic vertex-sign bound sqrt(31/q). For eight vertices in one connected component, leading constant sqrt(Σ even j≥2 C(8,j)(j−1)^2)=sqrt(1407). (The full 8-sign constant was sqrt2815.) At a disjoint union of two K4s the polynomial (1+6z²+z⁴)^2 gives smaller boundary count yet a larger cycle-rank exclusion from independent edge law. No change of graph embedding or prime labels was presumed.

## Dictionary
The user’s Gilbreath overlapping Rule90 triangles are governed by boundary parity, while the 4-vertex 8-tiling bank is the actual cut-space size 2^3. Here an arithmetic sign bank has a provable fair limit but its edge differences remain topologically constrained. Three roots are the K4 cycle-cut stencil, Paley reciprocal trace law and earlier independent-copy conflict controls. The peer's Moore-57 graph witness and score-facet work similarly distinguish named cycle structure from pair margins. Not a proof of actual consecutive-prime sign independence, Gilbreath, or any cryptographic result.
