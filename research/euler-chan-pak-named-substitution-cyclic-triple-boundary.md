# Named substitutions see exactly the cyclic-triple hypergraph

Combine the [vacancy odd-cycle expansion](https://github.com/eliottcassidy2000/math/blob/3d68b788071edd21bc461bdbad21e7cb36fb627d/research/euler-chan-pak-vacancy-odd-cycle-cover-expansion.md), the [occupied-run substitution law](https://github.com/eliottcassidy2000/math/blob/463f18a5c9346960362fe8d484624eee8b7bb0d8/research/chan-pak-vacancy-polynomial-module-congruence-backedge-cone.md), and [Boussaïri–Ille–Lopez–Thomassé's interval-inversion theorem](https://perso.ens-lyon.fr/stephan.thomasse/liste/bilt.pdf). For tournaments on the same named vertices, the following conditions are equivalent:

1. The same named triples are directed triangles.
2. Every independent substitution of the same named tournament at each vertex gives equal vacancy polynomials.
3. The vacancy polynomials agree after transitive doubling of every named subset of at most three vertices.
4. The tournaments are joined by a sequence of reversals inside modules, each legal at the stage where it is used.
5. Hamilton-path counts agree on every named induced subset.

For (3) to (1), the directed-triangle count of a transitive blowup with multiplicities m_i is the multilinear polynomial Σ_(cyclic triples ijk) m_i m_j m_k. On N vertices, twice this count is the coefficient of k^(N−3) in the vacancy polynomial. The third mixed difference between multiplicities 1 and 2 at a named triple is exactly its cyclic indicator. Hence only the eight corresponding duplications are needed, with the coefficient index adjusted to each board size. (2) trivially implies (3).

The cited interval theorem gives (1) to (4). A module reversal preserves the vacancy polynomial since path covers inside the module correspond by reversing every path, and the occupied-run substitution law uses only those cover counts. After arbitrary vertex substitution, reverse the entire expanded module and then each individual constituent block inside it. The first step reverses each inter-block arc of the module; the latter steps restore each block's internal arcs, and all these reversals are legal. This proves (4) to (2). Also the intersection of a module with any induced subset is still a module there, yielding (4) to (5). Conversely the induced counts on triples are three when cyclic and one otherwise.

## A nonuniform fourth mark breaks the equivalence

Attach an apex pointing only to a named vertex u, so all other old vertices point to the apex. Subtracting the old triangle count from the new reads the outdegree of u. Repeat after doubling a distinct old vertex v, still letting the apex point only to u. The difference of these two degree reads is exactly 1[u→v]. Every quantity is obtained from the same type of vacancy-polynomial coefficient. Thus a nonuniform mark can recover the directed edge that uniform substitutions deliberately forget.

Here is a strong example. Let C be a directed triangle and s,t singletons. Order the inner modules as C→s→t or s→C→t. To each add vertices a,b with a beating the whole inner block, the block beating b, and b beating a. On labels (a,c0,c1,c2,s,t,b) the binary outneighbor rows are:
```
62,116,120,114,96,64,1
62,100,104,98,110,64,1
```
Their common named cyclic triples are 016,026,036,046,056,123. Both have exactly 51 Hamilton paths. Add vertex 7 pointing only to s, equivalently add 128 to each row except row 4 and append row 16. The counts split as **123 versus 291**; all named vertices remain in one strongly connected component. The counts can be checked by subset path DP: start D[{v},v]=1 and extend along outgoing arcs to vertices outside the subset.

Thus uniform carrier searches may merge by the named triangle hypergraph, but a search that attaches nonuniform terminal marks must not make that identification. This equivalence does not establish eventual exact Chan–Pak coverage.
