# Erdős #40: the CRT parabola, exact carry peaks, and a sharp two-prime thinning barrier

This follows [the finite-field splice](https://github.com/eliottcassidy2000/math/commit/7491398a84348ec62b673a1c82f555419787988f) and [the moving carry-frontier bound](../erdos40_moving_carry_frontier_power_width_20261208.md). Write [v]_M for the least nonnegative residue and encode x by x+2M[x²]_M, for 0≤x<M. The ambient length N is of order M². Counts below are ordered.

## 1. Exact peak for every odd modulus, not just p^r

If M=∏p^r is odd, the full peak is
\[
\max_s r(s)=\prod_{p^r\parallel M}p^{\lfloor r/2\rfloor}\,2^{\#\{p:r\text{ odd}\}}.
\]
The radix guard fixes both modular sum coordinates at any physical sum. With those coordinates u,v, first-coordinate solutions are roots of (2x−u)²=2v−u². For p^r a nonzero square with valuation 2d<r has 2p^d roots; zero has p^floor(r/2) roots. To attain the simultaneous maximum when any r is odd, choose t by CRT to be zero in even factors and p^(r−1) in odd factors. All roots x of x²=t are then nonzero mod M. Pair x with M−x; all these pairs have the same *integer* sum M+4M[t]_M. If every r is even, take h=√M and pair the points x=hi, 0≤i<h, at i+i'=h−1; all second coordinates vanish. Direct ordered convolution checked all odd M from 3 through 259 and reproduces 19 and 37 at M=19²,37² and sums 342,1332, respectively.

## 2. Fixed prime powers: thinning cannot recover the exponent

Let M=p^r, h=p^ceil(r/2), L=p^floor(r/2). This upper bound applies to any polynomial congruence y=f(x), not only the parabola. One row x=a+ht has an affine second coordinate mod M since h²=0 there. For fixed t+t' the ordinary second-coordinate sum can take at most two values. The row has fewer than 4L distinct sums, hence ≤2√(RL) retained points under ordered cap R. Total ≤2h√(RL)=O_p(√R N^(3/8)). More generally for composite M take h=∏p^ceil(r/2) and L=M/h, giving O(√(RMh)).

For the prime-power parabola, a cyclic Sidon subset T of Z/LZ of size ≫√L supplies an order-matching construction: retain t∈T in every row. One can get T by placing an integer Sidon set in [0,L/2), so modular pair equality remains ordinary; a prime-field parabola at an auxiliary prime of order √L gives such an integer set. Local root lifting determines the unordered row pair at any sum: if z is an alternative to x,y, (z−x)(z−y)=0 mod p^r makes some factor divisible by h. The low digit fixes the unordered t-pair modulo L. Assigning it to the two rows gives cap at most 4. At r=2, different rows individually determine the lift, giving cap 2.

## 3. Two distinct balanced primes: a different mechanism, the same sharp 3/8

For M=pq with p,q odd primes of comparable size, an arbitrary thinning with ordered cap **2** also has O(N^(3/8)) points, and that exponent is sharp. Here the mechanism is *not* ring nilpotence.

Use CRT to treat selected x as cells of a p×q grid. The two modular readings of a pair determine its unordered two first-coordinate residues at p and separately at q. Thus at each modular pair sum there are at most two unordered pairs. A collision of two different ones exists precisely for opposite diagonals of a fully selected rectangle.

For exact integer sums, partition selected points by the half containing x and the half containing [x²]_M (four cells, each coordinate spans less than M/2). Within each cell both pair-coordinate sums vary in ranges of length less than M. So two modularly equal coordinate sums are equal as integers there, simultaneously. Each cell must be rectangle-free. For a p×q rectangle-free set with column degrees d_j, ∑_j binom(d_j,2)≤binom(p,2); by Cauchy the cell has O(p√q+q) points. Summing over the four cells gives O(M^(3/4)) when p and q are comparable.

Conversely, choose a prime t of order √min(p,q) with t²≤min(p,q). Mark rows by the t² points of the affine plane over F_t and columns by the t² nonvertical lines, choosing arbitrary injective CRT labels on each side. Place a selected input at each incidence. The t³ incidences are rectangle-free because two points cannot lie on two distinct lines. This yields ordered cap 2 even before breaking arithmetic carries, and t³ is of order M^(3/4)=N^(3/8). Thus splitting the prime-power into two comparable *different* primes still does not rescue this exact cap. It does not settle larger fixed caps with many varying primes, or the extension-field integer lifting problem.

The same geometry distinguishes the small separation budgets: two independent CRT binary choices make four ordered paths at a physical center when both carry bits agree; rectangle-free incidence removes exactly that joint choice, rather than discarding either residue reading.
