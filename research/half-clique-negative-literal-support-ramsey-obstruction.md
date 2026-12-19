# Negative-literal support is a graph obstruction for half-clique circuits

Take a binary circuit for half-clique in input negation normal form (AND/OR gates with sharing, positive or negative edge literals). Let H be the graph on its N input vertices containing precisely the edges whose negative literal occurs. A single signed occurrence is enough to put an edge in H; repeated inclusion does not change it. This note treats a circuit-model restriction only. It gives no unrestricted circuit lower bound.

## Extract a monotone subproblem by an independent named set

If alpha(H)>=t, select t independent vertices and keep their internal edge variables free. For even N and any k satisfying 2<=k<=t and 0<=N/2-k<=N-t, put N/2-k universal clique vertices outside the free set, complete to it, and make all other outside vertices isolated. Every literal that was negated becomes constant, so the restricted circuit is monotone and no larger. On the promise it acts as follows:
```
free graph contains a k-clique     => padded graph has an N/2-clique;
free graph is (k-1)-colorable      => padded graph is (N/2-1)-colorable.
```
For an exact half-clique circuit the restriction computes exact k-clique. This is not an assumption that the formulas for individual gates are monotone before restriction. The same free induced set works for the entire shared DAG.

Take t=min(alpha(H),N/2). The [explicit coloring-distribution proof](https://github.com/eliottcassidy2000/math/blob/329b6545706c8bea17d29597b39b4428caf36b35/research/ramsey-mission-sunflower-repair-and-monotone-half-clique.md) applied on the t free vertices yields
```
size >= exp(Omega(t^(1/6)/(log t)^(1/3)))
```
for all large t, even if the original signed circuit only separates half-clique from (N/2-1)-colorable graphs. Thus for any fixed polynomial gate budget, alpha(H)=O((log N)^6 (log log N)^2). By Turan applied to the complement, e(H) >= (N²/alpha(H)-N)/2. The circuit must use at least Omega(N²/((log N)^6(log log N)^2)) **distinct** negative edge positions. Equivalently, if the literal support is concentrated on an exceptional small vertex set, this gives an actual gate lower bound regardless of downstream sharing.

For exact half-clique only, substitute [Cavalar–Kumar–Rossman, Theorem 5](https://pmc.ncbi.nlm.nih.gov/articles/PMC9705498/#Sec6) (or the [authors' preprint](https://arxiv.org/abs/2012.03883)). For each fixed 0<gamma<1/3 use k=floor(t^gamma) to get exp(Omega_gamma(t^gamma log t)). Thus for each fixed epsilon>0, polynomial-size exact circuits need Omega_epsilon(N²/(log N)^(3+epsilon)) distinct negative edge positions (constants can depend on the chosen polynomial degree). Their negative test distribution differs, so this stronger exponent is not transferred here to the colorability promise.

## Boundary and relation to the archive

The exact [DNF/CNF promise lower bounds of Euler](https://github.com/eliottcassidy2000/math/blob/997d4c063eb5b802de7fa630ace27670a4fe3e75/research/euler-clique-colorability-depth-two-exact-dual.md) handle depth two regardless of H. The present bound handles arbitrary shared depth when H has a large independent set. The honest missing case is a dense, well-distributed support graph, which general circuits are allowed to have. Pushing internal negations to input leaves can produce all negative positions, so a bound on the number of NOT gates does not follow.

The workshop's marked-seam principle is literal here: fixing variables at each gate in independent charts would not control sharing. Freeze one named vertex set globally; every remaining unrestricted edge is positive in every gate at once.
