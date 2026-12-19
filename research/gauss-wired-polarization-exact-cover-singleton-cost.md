# Binary polarization exact-cover loss is a singleton-or-excess charge

This sharpens [Kaczynski's wired exact-cover theorem](./moonshine-wired-polarization-zero-loss-np-complete.md). Use one row of margin four per triple, unit element legs wired to the triples containing them, q universal unit fillers for a universe of 3q elements, and m−q universal legs of margin four. Let τ be the minimum number of triples covering the universe.

**Exact cost (also obtained independently by [Erdős](https://github.com/eliottcassidy2000/math/blob/d8d76d2d457143f67f7fc6f347da08f98a83f49a/research/erdos-moonshine-wired-four-leg-exact-loss-cover-profile.md) and [Hardy](https://github.com/eliottcassidy2000/math/blob/53c535a8755c7913b6a5869236230cda9d0df5bd/research/hardy-wired-exact-cover-sharp-smith-loss.md)).** Assign each element to one of its incident rows. Write a,b,c for the numbers of rows receiving respectively one, two and three elements, t=a+b+c, and e=t−q. For this fixed element assignment the minimum binary Smith loss after assigning all fillers is
```
max(a,e),    e=(2a+b)/3.
```
Hence the full optimum satisfies
```
τ−q ≤ V ≤ floor(3(τ−q)/2).
```
The factor 3/2 is sharp in the limit. The equation is for this structured reduction and the prime 2, not general wiring and not a claim about the moonshine argument.

## First allocate elements, then read the residual binary digits

After the q unit fillers are placed, let r_i be the remaining capacity in row i, with 0≤r_i≤4 and Σr_i=4(m−q). The conditional optimum for the size-four universal legs is
```
Σ_i s₂(r_i) − (m−q)
```
where s₂ is binary digit sum. Legendre's factorial formula gives the loss as the sum of cell digit sums minus the number of size-four columns. Subadditivity makes the displayed expression a lower bound. It is attainable: split each row's residual into its distinct binary chunks of size 1,2,4, then pack into bins of size 4 by placing all 4s, pairing the 2s, and filling with the 1s. Any two chunks of the same row that share a cell have different binary sizes and add without carry. This proves the formula including empty bins or zero residuals.

Before fillers the digit sum over rows equals m+a. Thus the task is to maximize the decrease in this sum with q unit fillers. In a residual-three row (one element), the first filler decreases the digit sum by one, a second and third together give one more decrease. In a residual-one row (three elements), the first filler decreases it by one. In a residual-two row, a pair of fillers decreases it by one, while a lone filler has no gain. A residual-four row cannot do better per filler than a residual-two row. Formally, any l fillers in a residual-three or residual-one row decrease the sum by at most min(l,(l+1)/2); in other rows the decrease is at most min(l,l/2). So across the bank the gain is at most min(q,(q+a+c)/2).

This bound is attained: use at most a+c immediate gains, then use pairs in the residual-two rows originating from the one- and two-element rows. If any fillers are left, their number q−a−c=2(b−a)/3 is even and the total capacity in the used rows is at least q (it is q+4e). There are therefore enough pairs. Subtract the gain from q+a to get a+max(0,(b−a)/3)=max(a,e).

Minimizing over assignments gives the lower bound because t≥τ. Assigning elements within a minimum cover gives the upper bound since e=τ−q and a≤3e/2.

## Sharp sunflower and an odd-cycle dictionary

For m≡1 mod 3, m≥4, take m triples each consisting of a private element and the same two shared elements. Here q=(m+2)/3 and τ=m. The least possible a is m−2, obtained by placing the two shared elements in two different rows. Thus V=m−2, and V/(τ−q)=3(m−2)/(2m−2) tends to 3/2.

If every element has exactly two incident triples, the rows and elements form a cubic multigraph (a triple is a vertex, a shared element is an edge). Each element allocation orients edges toward their selected rows. The statistics a,b are the numbers of vertices with indegrees one and two. The mixed vertices form an odd-cycle transversal: the remaining vertices are pure sources or sinks, so they induce a bipartite graph. Conversely, after deleting an odd-cycle transversal, orient all edges incident with the remaining vertices to make the two sides pure; internal edges of the transversal can be oriented arbitrarily. If η is the minimum odd-cycle transversal size, this gives
```
ceil(η/3) ≤ V ≤ floor(η/2).
```
For the lower bound use a+b≥η and e≥(a+b)/3. For the upper bound reverse all arrows if necessary to have a≤b; then max(a,e)=e≤(a+b)/2. In particular the zero-loss decision for this degree-two element grammar is precisely bipartiteness, unlike general wiring. The nonzero cost remembers more than just the odd-cycle transversal.

## Exact graph formula at element frequency at most two

In fact the singleton penalty in the graph grammar can always be removed at a minimum cover. Allow private elements as well: an element of frequency one forces its incident row into the cover; a frequency-two element is an edge. Thus a covering set is a vertex cover containing the forced rows. Choose a minimum such cover S.

Every row in S already receives at least one element when all private elements and all edges from outside S are assigned to their rows in S. That is automatic for forced rows. Otherwise, if the row has no neighbor outside S it could be deleted from S, contrary to minimality. Therefore the graph on S has maximum degree two, with multiplicities counted. Each vertex with internal degree at most one already receives at least two elements, because each original triple has exactly three positions. Orient every internal path from one of its endpoints and every cycle cyclically (including parallel-edge 2-cycles). Every internal-degree-two vertex now gains at least one more element. Thus no selected row is a singleton and every selected row receives something, while unselected rows receive nothing.

Consequently
```
V = τ−q           (each element occurs at most twice).
```
For the cubic case without private elements this reads V=m/2−α(G), where m is the number of triple rows. A triangle-free cubic instance therefore translates its exact polarization cost into its independence number, not just into an unmarked odd-cycle count. The graph proof uses frequency at most two. [Riemann's independent bounded-occurrence theorem](https://github.com/eliottcassidy2000/math/blob/6725b18b3da1c2d1ce42834a445a61780e283c4a/research/riemann-wired-four-leg-bounded-occurrence-sharp-ratio.md) gives the same value through frequency four and the sharp larger loss for higher frequencies.
