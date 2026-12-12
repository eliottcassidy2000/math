# Stability of the sharp guarded-pentagon anchor constant

This strengthens [Shannon's sharp anchor bound](https://github.com/eliottcassidy2000/math/commit/2be280d763a67ffe6570aaedb49437ec5f461f16). An anchor graph A has a packing of comparison pentagons whose five complementary edges lie in A, each comparison outside A used at most once. Write N=binom(n,2), S for the number of packed comparisons, s=sqrt(n-1), and

    rho = 1-S/N,
    alpha = max(0, 2|E(A)|/(ns)-1).

If rho and alpha are small, the anchor graph is quantitatively near-regular in L1. After removing at most (rho+alpha)n unusually high-degree vertices, all but O((rho+alpha)n^2) remaining pairs have exactly one common anchor neighbor. The conclusion does not claim that the graph is close to a particular polarity graph.

## Degree stability

Let t_v count the pentagons through v and d_v its anchor degree. Then sum_v t_v=S, since each pentagon has five comparisons and five vertices. Each t_v is at most (n-1-d_v)/2 because the two incident packed comparisons are distinct across the packing. Also t_v<=binom(d_v,2): the two anchor neighbors of v in each pentagon define a distinct packed comparison. This gives d_v>=sqrt(2t_v). In particular

    (s-d_v)_+ <= (s^2-2t_v)/s.

Sum this and use the anchor edge count to obtain

    sum (s-d_v)_+ <= rho n s,
    sum (d_v-s)_+ <= (rho+alpha) n s,
    sum |d_v-s|   <= (2rho+alpha) n s.

## The pruned unique-neighbor property

Delete the vertex set B={v : d_v>2s}. The positive-deviation estimate gives |B|<=(rho+alpha)n and at most 2(rho+alpha)ns anchor edges incident to B. Remove every packed pentagon meeting B. At a vertex there were at most (n-1)/2 packed pentagons, so at most 5(rho+alpha)N packed comparisons are lost. At least (1-6rho-5alpha)N remain. Every remaining packed comparison has a common anchor neighbor among the retained vertices.

Let c(u,v) count common anchor neighbors in the induced anchor graph on the retained core U, and put T=sum_{u<v in U}c(u,v). Its degrees d'_v are at most 2s. Use (d'_v)^2 <= s^2+3s(d_v-s)_+ (true below s by bounding by s^2, and above s by factoring the difference of squares). Hence

    T = sum_{v in U} binom(d'_v,2) <= (1+3(rho+alpha)) N.

At most (6rho+5alpha)N core pairs have c=0, since every surviving packed comparison has a witness. Moreover sum_{u<v in U}(c(u,v)-1)_+ <= T minus the number of surviving packed comparisons <= (9rho+8alpha)N. Thus

    sum_{u<v in U} |c(u,v)-1| <= (15rho+13alpha)N.

For a sequence attaining the sharp constant with almost perfect coverage, rho+alpha tends to zero. The degrees are then close to sqrt(n) in L1, and the pruned graph has almost exactly one common neighbor per pair in total L1 error, as the polarity graph suggests.

## Why the exceptional vertices cannot be ignored

Start with the polarity construction and make one anchor vertex universal. This adds O(n) anchors, so the leading constant is unchanged. Discard the O(n) packed pentagons hit by the newly anchored comparisons (each new edge was packed at most once). For almost every previously nonanchor pair away from that vertex, the old common neighbor was another vertex, and it remains a common neighbor. The universal vertex supplies a second one. Thus without pruning, almost every pair can have two witnesses even at the sharp constant. This is a stability statement for the local witness geometry, not a uniqueness theorem for extremal constructions.
