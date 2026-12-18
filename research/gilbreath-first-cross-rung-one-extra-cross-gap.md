# One extra cross read cannot improve the first balanced rung

Let A,B have even size s≥4. Query edges of a simple graph on A∪B. Every cut whose chosen side uses odd numbers of vertices from both shores must have at least 2s−1 query edges. The [minimum-cross optimum](https://github.com/eliottcassidy2000/math/blob/3ebb6fdf4871f5d067acb2af5aa4bcdc7afa7d8e/research/gilbreath-first-cross-rung-exact-minimum-cross-budget.md) uses s cross edges and s²−M total, where M=max_r min(binomial(r,2), s/2−r).

**A bank with exactly s+1 cross edges needs at least s²−M+1 total reads.** Thus any improvement on the current upper bound must use at least s+2 cross reads. More generally, a bank touching every vertex across the seam needs at least s+ceil(s/3) cross reads.

## Proof

For a∈A, b∈B, write degree across the seam as c, internal omission degree as u, and test the cut on {a,b}. It requires
```
u(a)+u(b)+1 ≤ c(a)+c(b)−2 1_{ab is queried}.
```
Both shores cannot have a cross-isolated vertex. If neither does and there are s+t cross reads, each shore has at most t vertices of cross degree ≥2. Those vertices have total cross degree at most 2t on each shore. Every cross edge must touch at least one of them, since a queried degree-one to degree-one edge fails the displayed test. Hence s+t≤4t.

At t=1, therefore, exactly one shore, say A, has a cross-isolate. B has all cross degrees one except a single vertex of degree two. The test against a cross-isolate gives u(b)≤c(b)−1; because positive omission degrees cannot be supported on one vertex of a simple graph, B is internally complete.

Let R⊂A be the vertices incident to at least one of the s−1 degree-one vertices of B. A vertex outside R has either no cross edge, or just one edge to the unique degree-two vertex. Testing against a degree-one vertex in the former case and its own neighbor in the latter shows it has zero internal omissions. A vertex a∈R, tested against one of its degree-one neighbors, satisfies u(a)≤c(a)−2. Consequently with r=|R|, all internal omissions lie in K_R, and their number D satisfies
```
D≤binomial(r,2),      2D≤s+1−2r.
```
Evenness rounds the second bound down to 2D≤s−2r, exactly the minimum-cross capacity. With s+1 cross reads the total is s²+1−D≥s²+1−M. Only two-site cuts were used for the lower bounds.

This does not settle banks using s+2 or more cross reads, and the readout optimization does not prove a prime-gap statement.
