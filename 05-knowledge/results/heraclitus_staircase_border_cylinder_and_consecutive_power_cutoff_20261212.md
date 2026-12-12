# What a staircase border retains: winding, unit distance, and a complete consecutive-power cutoff

## 1. Equal Young borders are not equal port graphs

Start with n framed tournament vertices and their nonspine chord cells. Add two vertices, so the new frame is 0,…,n+1. Use the staircase coordinates u=i, v=n+1−j for a chord i→j with j−i≥2. The available cells have u,v≥0 and u+v≤n−1. The [old two-staircase construction](https://github.com/eliottcassidy2000/math/blob/88cf2866f89d4a8048d22c33499f03daf99e5e28/07-reflections/the-two-staircases.md) puts the old diagram in the interior, at u,v≥1. Its two legs plus the shared corner are the free chords incident to either added endpoint. Alternatively keep the old diagram at the coordinate corner, u+v≤n−3. The two appended hypotenuse strips are then exactly the chords with gaps 2 and 3. Both borders have 2n−1 cells; the equality is in the unmarked Young shape, not the graph on the slots.

For n≥3 the leg graph contains exactly n−2 triangles: they use the edge joining the two endpoints and one of their n−2 common neighbors. The strip graph has no triangles (the sum of two allowed positive gaps is at least four), but already on ports 0,1,2,3,4 it has the cycle 0→2→4→1→3→0 when edges are read *undirected*. Thus its odd girth is exactly five. From width n≥5 the leg graph cannot be an injective unit-distance graph in the plane, because two adjacent vertices cannot have three common unit neighbors (two distinct circles meet at most twice). The two strips, by contrast, sit in an explicit infinite injective unit-distance graph, below.

This is not a claim that a frameless oriented tournament is an undirected graph, or that moving the diagram preserves its path counts. It pins down a new obstruction to identifying the two equal-area boundary moves.

## 2. The strips are a cylindrical square lattice, with parity measured by winding

For distinct positive coprime gaps a,b the graph on integers with edges of difference a or b is the square grid modulo the lattice translation (b,−a). Indeed (s,t) maps to as+bt, and the kernel is exactly Z(b,−a). The graph embeds topologically in a cylinder, hence in a punctured plane. A closed walk with winding w lifts to a path of displacement w(b,−a), so its length modulo two is w(a+b) modulo two. If a,b are both odd the graph is bipartite. Otherwise its odd girth is exactly a+b: a nonzero winding costs at least that Manhattan length, and taking b successive +a steps and a successive −b steps makes a simple cycle of that length (coprimality prevents an intermediate coincidence across the two runs). For the Young strips (a,b)=(2,3), oddness is literally odd cylinder winding.

There is also an injective **Euclidean** unit-distance realization for this (2,3) strip, which is a separate assertion from topological planarity. Let U_s have successive increments, repeated with period 3,
```
(1,0), (1/4, sqrt(15)/4), (1/4, −sqrt(15)/4).
```
Let V_t have successive increments, repeated with period 2,
```
(3/4, sqrt(7)/4), (3/4, −sqrt(7)/4).
```
Take U_0=V_0=0. The two total drifts are both W=(3/2,0), so U_s+V_t descends under (3,−2), and each edge has unit length. Among representatives 0≤s<3 and 0≤t<2, the height is one of 0,sqrt(7)/4,sqrt(15)/4 and their sum. The only repeated heights give differences of 1 in the first coordinate; these are not multiples of the drift 3/2. Thus no two distinct vertices coincide. A 3-coloring of the five-cycle modulo 5 gives a 3-coloring of the infinite graph, and the odd cycle makes it sharp. This is a Hadwiger–Nelson example, not a new bound for the plane.

The parity comparison with Moore cycles is literal at the level of rooted arms: the degree-two diameter-k Moore graph is C_(2k+1). Reflection fixes the root and swaps k pairs, leaving an opposite edge; at even length C_(2k) it also fixes an antipodal vertex. The bipartite double cover of C_(2k+1) is C_(4k+2), not another odd Moore cycle. The K5/K3,3 comparison is a different planar distinction: K5 violates e≤3v−6 by one; the bipartite K3,3 avoids triangles but violates e≤2v−4 by one. They are not literally planar duals. Likewise neither model proves any Collatz orbit statement: cylinder winding is an additive return at a fixed quotient, not the 3x+1 dynamics.

## 3. The consecutive power towers end after squares, at every width and stride

Use the [earlier consecutive-balance and parity-gap result](https://github.com/eliottcassidy2000/math/blob/88cf2866f89d4a8048d22c33499f03daf99e5e28/05-knowledge/results/consecutive_power_balance_and_parity_gap_20261209.md). With k≥1 and unit stride, assign the root of C_(2k+1) the center x, and the k reflected pairs the values x−j,x+j. Compare x−k,…,x against x+1,…,x+k, in a common exponent p. The signed polynomial is
```
F_p(x) = x^p − 2 Σ_(r odd) binom(p,r) x^(p−r) Σ_(j=1..k) j^r.
```
This explains geometrically why every even moment cancels in the pairs. At p=1 and p=2 the unique positive pivots are k(k+1) and 2k(k+1), recovering the user's two displayed towers. At a general stride d, replace x by center/d; any rational center and nonzero rational stride still demand a rational x.

**New completion:** there is no positive rational pivot for any p≥3 and any k≥1. The prior result already excludes p≤26 and k≥ceil(p/2); the complementary range is excluded by the following valuation gate. Any rational root is integral by monicity, and it must be even by reduction modulo two. Put K=k(k+1), s=v₂(K). For all odd r≥3,
```
v₂(Σ_(j=1..k) j^r) = 2s−2.
```
Here is an elementary proof. If s=1, k≡1 or 2 mod 4, so the number of odd summands is odd. If s≥2 take M to be the even member of k,k+1, so v₂(M)=s. Sum over 1,…,M−1 (adding M^r if needed has no effect at the target precision). Pair j and M−j. Their sum is r M j^(r−1) modulo 2^(2s), and the midpoint (M/2)^r vanishes modulo 2^(2s−1). For an even positive exponent e, a complete block modulo 2^h has power sum 2^(h−1) modulo 2^h: pair its two halves for h≥2, starting at h=1. There are M/2^s odd-many such blocks at h=s−1. Thus the paired sum has valuation s+(s−2), as claimed.

For odd p the constant term of F_p has valuation 2s−1; every other odd-moment term with r≥3 carries at least two extra powers of x. If p>2s−1, then both the leading term and the r=1 term have higher valuation, which is impossible at a nonzero root. For even p divide by x. Its constant term now has valuation v₂(p)+2s−1. Every other r≥3 term has valuation at least two higher, because v₂(binom(p,r))≥v₂(p) for odd r (use (p/r)binom(p−1,r−1)). If p>v₂(p)+2s then the leading x^(p−1) and the r=1 term pKx^(p−2) also have higher valuation. In either parity a necessary condition is
```
p ≤ v₂(p) + 2 v₂(k(k+1)).
```
In the old unresolved regime p≥27 and k<ceil(p/2) the right hand side is at most 3 floor(log₂ p)<p, a contradiction. The same gate forces the even member of k,k+1 to be divisible by an exponentially large power of two, whereas the real pivot bracket forces k to be at most linear in p. This excludes all consecutive arithmetic-progression rows with the stated one-extra-term shape, not arbitrary nonconsecutive sums of powers.

The square rows have a separate exact Pythagorean compression, already observed in the prior source: with b=2k(k+1), one has (2k+1)²+b²=(b+1)². The odd leg is the number of ports in the rooted odd-cycle chart. In the [standard Berggren tree](https://doi.org/10.2307/3613860), the classical positive branch
```
[1 −2 2; 2 −1 2; 2 −2 3]
```
takes (2k+1,b,b+1) to (2k+3,b+4k+4,b+4k+5). Thus the consecutive-square family follows *one ray* of the ternary tree from (3,4,5). The ternary tree, the odd Moore cycle, and the planar strip carry different adjacency rules; the common marker is k, not an identification of the graphs. The nonconsecutive cubic, quartic, and higher families posed in the thread remain a distinct research target. [Separate cubic family and octic finite frontier](heraclitus_nondilating_centered_cubes_and_distinct_octic_frontier_20261212.md).

**Checks.** Direct integer summation reproduced the odd-power valuation in 5,760 cases (1≤k≤192, odd 3≤r≤61). The small-width valuation inequality was verified in 3,539 cases for 3≤p≤120 (omitting only the harmless p=4,k=1 where the earlier low-power theorem applies). Neither check is needed for the proof.
