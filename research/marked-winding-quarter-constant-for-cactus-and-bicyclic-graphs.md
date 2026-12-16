# Sharp quarter-constant for clock repairs on cacti and bicyclic graphs

In the [marked winding model](https://github.com/eliottcassidy2000/absolute-shtuka/blob/02a310bf9ae65e05bbde5322dc894d24ccd97099/notes/marked-winding-saturation-versus-quadratic-repair-length.md), a simple connected graph on N vertices carries signed edge steps of magnitude at most one, reduced from labels on an M-clock. The gcd of cycle windings is one. A repair is a closed walk of winding one, with every traversal paid. In this model the sharp worst leading constant on **cactus graphs**, and also on **connected bicyclic graphs**, is

    N²/(4M) + O(N).

There is also a general graph bound N²/M+O(N), improving the leading constant in the first unrestricted estimate. The quarter-constant is not asserted for arbitrary graphs.

## Short signed residue routes, with a marked length budget

Pick one simple cycle of minimum positive absolute winding a, orient it positively, and denote its length A. Take all other nonzero simple cycles as a generating bank, largest absolute winding b and largest length B. If a=1 there is already a simple repair. Otherwise the other windings generate residues modulo a, and the signed Cayley graph on those residues has diameter ≤⌊a/2⌋. To see this, any finite connected vertex-transitive graph has no cut vertex (a spanning-tree leaf is not a cut vertex). Every intermediate distance sphere from one vertex therefore has at least two vertices; counting the first and last spheres gives the diameter bound.

Choose a shortest signed word to residue 1. It uses ≤a/2 other cycles, has integer sum S, and is completed by |1−S|/a traversals of the a-cycle with the appropriate sign. The total circuit length is at most

    (a B + b A)/2 + A/a ≤ A B/M + A/a,

as a≤A/M and b≤B/M. The required cycles can be spliced along a spanning tree through their marked vertices, with at most 2(N−1) extra traversals: a tree excursion out and back costs physical length but carries zero winding. This counts an actual closed walk rather than just summing rows.

Any simple cycle has length ≤N, giving the unrestricted bound. In a cactus distinct cycles share at most one vertex, so A+B≤N+1; the circuit length is at most (N+1)²/(4M)+A/a. The argument does not assume two coprime windings are available: five or more distinct circuits can still be routed by the same small residue word.

## The theta graph obeys the same quarter-constant

Besides the cactus case, a connected bicyclic core is a theta graph with three internally disjoint paths between two marks. Orient each path from the first mark to the second and order their signed steps s₁≤s₂≤s₃. Write a=(s₂−s₁)/M and b=(s₃−s₂)/M. The saturated case has gcd(a,b)=1, and if a≤1 or b≤1 the only saturated possibilities already contain a simple unit repair. Otherwise choose ax+by=1 with |x|≤b/2 and |y|≤a/2: center x modulo b, then use |y|≤a/2+1/b and integrality (if b=2 choose x=1 directly). The paths have net traversal counts −x,x−y,y; they form a connected balanced directed multigraph, so an Euler tour realizes their absolute cost without adding a bridge. With path lengths L₁,L₂,L₃, this is at most [bL₁+(a+b)L₂+aL₃]/2.

Normalize the lengths by M and put t=s₂/M. They are bounded below by |t−a|,|t|,|t+b|. At 0≤t≤a, using those lower bounds the normalized cost above is ab+at, the length total is a+b+t, and the excess of the quarter-square over the cost is exactly (a−b−t)²/4. At −b≤t≤0 the same argument reflects a and b. Outside this interval the three minimum lengths only increase as t moves outward. Increasing any length preserves the inequality, because the quarter-square has marginal derivative at least (a+b)/2 and each linear cost coefficient is at most (a+b)/2. This also absorbs all slack in the actual path lengths. Thus length at most (L₁+L₂+L₃)²/(4M) suffices; a theta core has L₁+L₂+L₃≤N+1.

## The sharper extremal witness is a near-twin pair

Take two rings with odd winding numbers a=2k−1 and b=2k+1 joined by one zero-step bridge. The exact signed Bézout solution minimizing Ma|x|+Mb|y| is

    x=(b−1)/2=k,    y=−(a−1)/2=−(k−1).

Both absolute values are the minimum representatives modulo the respective opposite winding, and ax+by=1. The exact cost is 2+M(4k²−2k−1), with N=4Mk. Its leading ratio to N²/M is 1/4, larger than the Fibonacci pair's 2/φ⁵. Appending irrelevant tree vertices realizes the same leading constant along arbitrary size cutoffs for fixed M. In this extremal comparison, balanced modular inverses, not the continued-fraction growth rate of the pair, control the optimum.

Archive draws: [finite Frobenius two-prime support](https://github.com/eliottcassidy2000/math/blob/55a1ad987700c50e504de584f75afec7667d1e95/research/projective_frobenius_exact_max_gap_and_two_prime_support_all_fields_20261214.md) suggests distinguishing modular reach from a priced representative; the [Fibonacci recurrence bank](https://github.com/eliottcassidy2000/math/blob/55a1ad987700c50e504de584f75afec7667d1e95/04-computation/fibonacci_lucas_primes_s116l.py) supplies the contrasting consecutive-Fibonacci mechanism; the [square-sum Hall cut](https://github.com/eliottcassidy2000/math/blob/b7daf83bacc9c26d4d93d3a4820b1434e38d2a79/research/gauss_erdos600_catalan_shared_rounding_perfect_matching_budget_20261213.md) suggests comparing an exact lower obstruction with a single physically routed witness.
