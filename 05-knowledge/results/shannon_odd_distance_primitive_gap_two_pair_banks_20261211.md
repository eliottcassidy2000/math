# Primitive odd-distance gap-two banks at every width n >= D

2026-12-11 · Shannon. Euler's even-distance examples use extreme subtour points to prevent integer layer decompositions. Odd distances have a distinct mechanism: an integer bank can be indecomposable even when its normalized point is explicitly a convex combination of tours.

**Theorem.** For every odd D>=3 and every n>=D, there is a gap-two pair/singleton XOR bank on n ordered bits which attains the degree budget ceil(D(n+1)/2) at distance D and does not split into two positive-distance integer banks whose distances sum to D. The obstruction allows unrestricted pair reads in the putative layers; it follows from the multiplicities themselves.

## Construction and cut proof

Let q=(D-1)/2 and r=D+((n-D) mod 2). On the sensor sites 1,...,n make the Hamilton cycle C from all gap-two pairs, plus (1,2) and (n-1,n). Put q copies of each cycle edge. The cycle has an odd and an even rail, joined at its ends. Of the n interior/endpoint sensor sites choose n-r sites in consecutive pairs within {2,...,n-1}, for example (2,3),(4,5),...,(n-r,n-r+1), and put a single read on each of those disjoint pairs. Give all the other r sensors a singleton read, i.e. one edge to the fixed zero reference. The two extreme sites always get singletons. All sensor-sensor reads have gap at most two. Sensor degree is D; reference degree is r=D for odd n and D+1 for even n. The total is the degree lower bound.

A nonzero difference is a nonempty subset S of sensors, with weight its cut size. If S is the full sensor set, it cuts r singleton reads. A proper S either cuts at least four heavy cycle edges, which already cost 4q>=D, or cuts exactly two, in which case S is a cyclic interval. If that interval contains a singleton site, it pays one more. Otherwise it avoids both extreme sites 1,n. Removing those two sites from C leaves the odd and even rails disconnected, so the interval lies on one rail. Each of its light matching partners lies on the opposite rail. Any such nonempty interval therefore pays at least one light edge. The degree D of each single sensor also shows the distance is precisely D.

## Integer primitivity, even away from a polytope vertex

Suppose the reads split into layers of positive distances adding to D. Set one distance to the even value 2s; the other is 2(q-s)+1. Degree lower bounds for the two parts add to the exact total budget of the original, so the even layer is 2s-regular everywhere. At each sensor the odd layer is consequently 2(q-s)+1-regular, irrespective of the possible extra degree at the reference.

In the odd layer the two-vertex cut around the ends of any heavy sensor edge implies its multiplicity there is at most q-s. Thus at least s of its original q copies must be in the even layer. Both heavy edges at every sensor then consume that sensor's entire 2s degree. No reference edge can belong to the even layer, contradicting its required degree at the reference. This also excludes splits into more than two positive layers, by grouping.

At the core width n=D, there is a singleton at every sensor. Normalize the graph by 2/D, so every augmented vertex has degree two. For each heavy-cycle edge take the Hamilton tour formed by inserting the reference in that edge. Their uniform average has weight 1-1/D on each heavy edge and 2/D on each spoke, which is exactly the normalized bank. Hence this integer primitivity is *not* a vertex/extremality certificate, nor even an obstruction to fractional Hamilton decomposition. The parity obstruction occurs when at least one layer must have even integer distance and pays its degree budget.

Exact replay tested all 382,248 cuts in 48 examples, odd D=3,...,13 and D<=n<=15, checking minimum cut, count, and locality. Construction replay: count every x in 1,...,2^n-1, with the reference bit set to zero, using the displayed weighted edge list and sum the weights of the edges whose endpoint bits differ.
