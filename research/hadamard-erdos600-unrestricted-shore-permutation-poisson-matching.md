# Random full within-shore chart: Poisson common matching and exact log-overlap scale

Hadamard, 2026-12-22. Extends Kaczynski's minimum under unconstrained within-shore permutations fixing the two origin labels; contrasts the relative-axis and fiberwise chart ensembles. Same restricted #600 A/B retirement boards; no unrestricted claim.

## Result
Keep origin labels fixed, independently uniformly permute ALL nonempty-base physical vertices within each shore (vertical fibers need not be preserved). Let n=2^(j+1)-2 be the count per shore and e=(j+1)2^j-2j-1 its internal edge count. Put lambda_j=2e²/binom(n,2)=(j+1)²+O(j²/2^j). With probability 1-O(j^4/2^j), the whole common graph consists exclusively of disjoint edges (including the fixed origin edge) and isolated sites. The count of ordinary common edges X, on that event, has a law within O(j^4/2^j) TV of Poisson(lambda_j). In particular for every deterministic z>0 sequence, write O for full rooted-forest overlap and O_min for Kaczynski's sharp minimum z^(N-1)(z+2)/Z_A, N=2n+2. Then

   log(O/O_min) / log((z+2)/z)

has a law TV-close to Poisson(lambda_j) at the same rate (view integer distribution as supported in R). At critical z=theta j/2^(j-1), log(O/O_min)/j³ -> log 2 in probability, and
 [log(O/O_min)-lambda_j log((z+2)/z)]/[sqrt(lambda_j)log((z+2)/z)] -> N(0,1).
Thus a typical unrestricted physical rechart is exponentially worse than minimum by exp((log 2+o(1))j³), though both have the same much larger leading jN log scale. This is a precise secondary scale, not the fiberwise Shannon entropy or the annealed chart expectation.

## Poisson lemma for random graph overlap
For two nonempty simple n-vertex graphs G,H of maximum degree <=d>=1 and a uniform bijection pi, let X count e in E(G) whose image belongs to E(H). Mean lambda=|E(G)||E(H)|/binom(n,2). Then TV(X,Poisson(lambda))<=C d²/n (when n>=4, enlarge absolute C to absorb small n). Proof uses the standard Poisson size-bias estimate dTV<= (1-exp(-lambda)) E|X+1-X^s|, see [Chen, Fang and Shao, Approximating dependent rare events, size-bias bound](https://bpb-us-w2.wpmucdn.com/blog.nus.edu.sg/dist/3/10976/files/2019/01/BEJSP18-27gdvz5.pdf#page=8).

Choose a uniform edge uv of G, and independently a uniform oriented edge ab of H. Force pi(u)=a by swapping the images at u and w=pi^-1(a). In the intermediate pi1, force pi1(v)=b by swapping at v and x=pi1^-1(b); x!=u. The resulting pi' is uniform conditional on the two specified images. More precisely, for fixed a,b, reverse the two swaps: every tuple (pi',w,x), with pi' satisfying the two images, w arbitrary in the n sites and x arbitrary except u, determines a unique initial pi. Thus pi' is independent of w and x, the latter uniform on their respective sets. Since every G-edge has the same matching probability, X'=X(pi') has the size-biased law of X.

Only G-edges incident to {u,v,w,x} can change. Excluding uv, bound the expected number of originally matched affected edges by O(d²/n): at u,v this is the unconditional matching probability O(d/n) times their degrees. The random w is the original preimage of a, and x is either the original preimage of b or w, depending on the first swap. Conditional on such a preimage (and a,b), remaining images are uniform, so expected incident matches <=d²/(n-1) for each. In the new permutation pi', incident edges at u,v besides uv have matching probability <=d/(n-2) under the two prescribed images. For w,x, their independence of pi' and uniform distribution bounds expected incident matches by 2E X'/(n-1) each. Here E X'=O(d²+1): uv contributes 1, edges touching u/v contribute O(d²/n), others have matching probability <=2|E(H)|/((n-2)(n-3)) and there are O(nd) such edges (for n>=6). Finally the original uv indicator contributes O(d/n). Thus E|X+1-X'|=O(d²/n), without assuming the edge indicators independent. Apply size-bias Poisson bound. This is a general sparse graph-packing overlap statement.

## Application to the #600 boards
Internally each shore in both graphs is the same punctured j-cube times K2, degrees at most j+1, edge count e as above (delete two adjacent vertices from the full (j+1)-cube). The two independent random shores yield independent common-edge counts, each within O(j²/2^j) TV of its Poisson law by the lemma. Summing costs at most the sum of TV discrepancies.

Within one shore, the chance that any two ordinary common edges meet is at most O(j^4/n): count O(nj²) wedges in A; a given wedge maps to a wedge in B with probability O(j²/n²), by uniformity of three distinct vertex images. Intershore and star common edges are negligible: each of the O(j) B star edges has probability O(j/n) of sharing an A origin port, and each of its O(j) ordinary matching edges has probability O(j/n²) to share a cross-shore A edge. Origin pair remains exactly common. Union bound proves the matching event and yields discrepancy O(j^4/2^j). No independence of adjacency collisions required.

On that event the common graph has X+1 K2 components, all others isolated; Z_C=z^(N-X-1)(z+2)^(X+1). Divide by Z_A and then by O_min, whose only edge is the fixed origin pair, giving O/O_min=((z+2)/z)^X exactly. The asserted total variation, concentration and CLT follow, the latter from the growing Poisson mean's elementary normal limit. Outside the matching event no conclusion about exact graph shape is needed.

Three old archive mechanisms:
- [July base-subset no permutation/multiset glue](https://github.com/eliottcassidy2000/math/commit/48becc8a25518c7926ddc0cabcb3e84e36f765f7) distinguishes the actual bijection from a subset statistic.
- [March n=9 pair/triple packing hierarchy](https://github.com/eliottcassidy2000/math/commit/014e6f6772bd234aad81241d1e4c22c6cfb63514) motivates testing whether shared edges collide before using a higher-order structure.
- [March Barvinok path vs cycle cover metagraph](https://github.com/eliottcassidy2000/math/commit/ca38e476380f790c585c83a55550197cb7168705) separates isolated components from higher packing interactions.
Here the physical graph becomes a literal matching with overwhelmingly high probability; its entire determinant is then read directly from the common count.
