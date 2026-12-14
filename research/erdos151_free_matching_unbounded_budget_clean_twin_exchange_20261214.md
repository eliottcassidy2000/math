# Erdős #151: an arbitrary free-edge matching at the degree-square boundary

Call an edge **free** if it is in no triangle, and a vertex set **safe** if it contains no ambient maximal clique of size at least two. The recent [Hadamard d−3 theorem](https://github.com/eliottcassidy2000/math/commit/7e95f956527b6614fbc762985fefd68fc55b96d8) and [Euler's odd d−2 theorem](https://github.com/eliottcassidy2000/math/commit/fee6af46956ff887bb17620b0fce2b4120d6c55f) aim for an actual one-vertex extension of a maximum-degree neighborhood. If we instead allow a local exchange, we can remove the edge-count limit entirely and lower the order threshold.

**Theorem.** Let G have maximum degree d≥3 and suppose its free edges form a matching, with **no restriction on its size**. If n≥ceil((d+1)(d+2)/3), there is a safe set of size d+1. The same conclusion holds at (n,d)=(18,6). In particular it holds at n≥floor(d²/2) for d≥6, allowing any free matching when (n,d)=(40,9), even a perfect one. This is a structured safe-set theorem for [Erdős #151](https://www.erdosproblems.com/151); it does not prove that the set contains a whole maximum-degree neighborhood and does not settle the unrestricted conjecture.

Fix a vertex v of degree d. Put S=N(v), U=V−(S∪{v}), u=|U|. Every clique inside S extends by v. If S plus any site in U is safe we are done, so assume all such extensions fail at the maximum-degree centers under consideration. An exterior site is exceptional when it has a free edge to S, otherwise ordinary. Every ordinary site must see a link edge: an obstructing ambient maximal clique includes the exterior site, and cannot have just two vertices because the site has no free edge into S.

Two exchange rules do the work.
1. Suppose T consists of the nonisolated vertices of S's link, and there is at most one isolated vertex x (under the matching hypothesis this is the only possibility). An ordinary site is clean when it sees precisely the endpoints a,b of a link edge in T, as measured **inside T**. Remove a and, if present, x from S. Add any clean sites for ab. A clique meeting a newly added site only sees b among the retained original vertices; all its vertices are adjacent to a, which is outside. A clique among retained original vertices extends by v. Thus two clean sites suffice if there was no x, and three suffice if there was one.
2. If a is marked by a free edge to an exceptional exterior site y, and y has no other neighbor in T, one can add y as well. It has no retained original neighbor and cannot be adjacent to any chosen clean site, since y–a is free and every clean site sees a. Thus one clean site plus y suffices without x, and two clean sites plus y suffice when x must be removed.

## When a maximum-degree center is a free endpoint

If one exists, choose it as v, with free neighbor x. No other free edge touches x. Then T=S−{x}, link degree in T is at least one, and every exceptional site has its distinct marked partner in T. Let b be the number of exceptional sites, so b≤d−1. Write X=2|E(G[T])|−(d−1)≥0 and D=Σ_(a∈T)(d−deg(a)). If r is the number of surplus incidences into T above two per ordinary site and one per exceptional site, the exact incidence count gives
  2u−b+r ≤ (d−1)(d−2)−D−X.
Let z count exceptional sites with a second T-neighbor. They use at least z of the surplus units. Thus the number C of clean ordinary sites obeys
  C ≥ u−b−r+z ≥ 3u−2b−(d−1)(d−2)+D+X+z.
Comparing with twice the number of link edges yields
  C−2|E(G[T])| ≥ 3u−(d²−1)+2(d−1−b)+D+z.
The stated threshold is exactly 3u≥d²−1. If the right-hand side is positive, some link edge gets three clean sites and rule 1 applies. Otherwise all its nonnegative terms vanish: b=d−1, z=0, and C≥2|E(G[T])|. Every T-site is then marked with a simple exceptional mate, and some link edge has two clean sites. Use rule 2. This covers the threshold including its equality case.

For the additional boundary n=18,d=6, we have u=11, |T|=5, X odd≥1, and r+X≤b−2. Thus b is 3,4, or 5. With b=3, X=1 and r=0 give eight clean sites over three edges, so rule 1 applies. With b=4, X=1 and r≤1 give at least 6+z clean sites over three edges. At most 1+z≤2 T-sites are either unmarked or have a nonsimple mate, so at most one edge has neither usable endpoint. If neither exchange rule applied, usable edges would have at most one clean site and the one bad edge at most two, giving C≤4. With b=5 and X=3, r=0, giving six clean sites over four edges, all marked and usable. Finally b=5 and X=1 gives C≥4+z over three edges, with z≤2 unusable sites; failure of both rules would give C≤3+floor(z/2), impossible.

## When no maximum-degree vertex is a free endpoint

Choose any maximum-degree v; now T=S and minimum link degree is one. All marked inside endpoints are deficient, so D=Σ_(a∈S)(d−deg(a))≥b and b≤d. Write X=2|E(G[S])|−d≥0, and define surplus r as before. Incidences give
  2u−b+r ≤ d(d−2)−D−X.
Consequently C≥u−b−r≥3u−d(d−2)−b+X. Therefore
  C−|E(G[S])| ≥ 3u−d²+d/2+X/2.
At 3u≥d²−1 and d≥3 this is positive. Some link edge gets two clean sites; rule 1 with no x applies.

At n=18,d=6 the inequality instead gives C≥9−b+X and |E(G[S])|=3+X/2. If there is no class with two clean sites, then b=6, X=0, and C=3. Of the five ordinary exterior sites exactly two are nonclean; they use both surplus units allowed by r≤2. Thus all six exceptional mates are simple and all six link sites are marked. Pick a link edge with a clean site and use rule 2 with no x. This finishes the extra boundary.

The novelty is the exchange, rather than a stronger estimate for one-site extensions: a whole clean class has a common ambient extender that can be removed **from the set**, not from the host graph. Archive draws: [regular Erdős clean-shadow counts](https://github.com/eliottcassidy2000/math/commit/05ddb4b5ce4edfd77f1c97569b08692f4b009a33) identify the two-neighbor read; [square-sum common-neighbor families](https://github.com/eliottcassidy2000/math/commit/48ea556f13dbc7c58fa67c8973de625fe0fd7cb1) motivate preserving all twins at one seam; [affine aliquot-20 boundary decoding](https://github.com/eliottcassidy2000/math/commit/5a0c0ba028993872c7d128c33cc8e6fd86a50c81) motivates moving the boundary before reading the local constraint. The count uses the actual free edges being a matching, not independence of their endpoints in the whole host.
