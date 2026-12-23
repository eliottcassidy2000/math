# Elliptic trace bounds sharply prune Paley mixed SCC cuts

Ordered session 161/223; pinned crypto-notes manifest directory 000120 (manifest only). Independent graph/arithmetic work, using Hasse's elliptic curve theorem and the DRT skew-area lemma 104. Source for Hasse: J. H. Silverman, The Arithmetic of Elliptic Curves, Chapter V, Theorem 1.1, https://www.math.ens.psl.eu/~obenoist/refs/Silverman.pdf#page=155 (proof via degree form of elliptic endomorphisms). No external cryptographic construction used.

For Paley(F_q), q≡3 mod4, let three distinct field elements a,b,c be named vertices. Their common outneighbor count N is exactly
8N=q-3+Σ_x χ((x-a)(x-b)(x-c))-4 τ,
where τ=1 if their induced tournament is transitive, 0 if cyclic.
Expand ∏(1+χ(x-a)) over all x; singleton sums zero, three pair sums -1. At x equal to a marked vertex the product contributes4 only when that vertex is beaten by both other marked vertices. Exactly one such marked sink exists in a transitive triple, none in a cyclic triple. This accounts for the correction. The character sum is minus the Frobenius trace of the nonsingular split cubic elliptic curve y²=(x-a)(x-b)(x-c); Hasse proves its magnitude <=2√q.

Thus every three named vertices have at most
B(q)=floor((q-3+2√q)/8)
common outneighbors; the same holds for common inneighbors (reverse all arcs). For a directed cut A→B with a,b>=3, both shore sizes are at most B(q), and 104 gives (a+1)(b+1)<=q+1.

**Mixed SCC cut theorem.** A Paley induced subset lacking both a source and a sink, if nonstrong, has size at most
- 2B(q), if B(q)<=sqrt(q+1)-1;
- floor(B(q)+(q+1)/(B(q)+1)-1), otherwise.
Indeed take its leading SCC as A, rest B. Both have at least3 vertices (no source or sink and tournament SCCs cannot have size2). For a<=b, if b<=sqrt(q+1)-1 then their sum <=2sqrt(q+1)-2. Otherwise use a+b<=b+(q+1)/(b+1)-1, increasing on this interval, so maximum bounded by endpoint B(q). The stated formula covers both intervals. It is asymptotic q/8+O(sqrt q), sharply smaller than the all-DRT mixed cut bound near q/4 from 109. This is an upper bound, not asserted attained generally.

At q27, B=4, giving mixed subset size<=8. At q127, B=18, giving size<=23; the precise finite triple max18 from 104 saturates the Hasse rounding but not necessarily the two-shore bound. In contrast dyadic DRT127 has a genuine mixed 3→31 tight cut of size34 (105–107), even though it has identical pairwise Gram. Thus the elliptic local trace detects a separation invisible to pure skew area alone.

Three roots: Paley elliptic trace dictionary and BSD local factor distinction, older 27/127 prime-power structures, and degree2→3 cycle/solid symmetry expressed as mixed SCC geometry. Hasse is a known theorem used here, while the combined cut fence is the independent result. No claim about a global BSD proof or uniform attainment.
