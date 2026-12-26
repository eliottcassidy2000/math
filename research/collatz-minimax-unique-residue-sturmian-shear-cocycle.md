# Minimax unique-residue tree is a Sturmian Stern–Brocot matrix cocycle

Extends the [sharp minimax least-modulus theorem](https://github.com/eliottcassidy2000/math/commit/01ec5297d2646fa3221d1012632d2a12375d0ad9). We classify the count of *hereditarily unique* slope-safe certificate classes (not all unique classes), for either charter or shortcut after the exact doubling correspondence.

On the shortcut rail, let alpha=log_2(3/2) in (1/2,2/3). For a slope-safe prefix ending at its jth O, write slope 2^(−t), t>=0. Inserting b E's before the next O is slope-safe when 0<=b<=floor(t), and the new t'=t−b+alpha. At each root residue class with one unique j-odd history, the next ternary digit uniquely specifies the current endpoint mod3. If that endpoint is zero, no O can follow; otherwise the admissible b's have one prescribed parity. Thus the number of extensions of each allowed parity is exact.

A residue class is *hereditarily unique* at depth j if its full h-O slope-safe certificate is unique at every prior ternary digit level, including j. Starting at j=1 there is one such class and t=alpha. At a unique parent with q=floor(t):
    q=0: b=0 is unique;
    q=1: b=0 or 1 (different children) are each unique;
    q=2: only b=1 is unique (the b=0 and b=2 gate digits coincide);
    q>=3: no unique child (each allowed parity has at least two b's).
The q>=3 case is never reached by the hereditary tree: q=2 with b=1 gives t'∈[1+alpha,2+alpha), and q<=1 gives t'<3. Different parents remain disjoint modulo lower ternary powers, so the recursion is exact for this hereditary definition.

Since t=j alpha−integer, its fractional part is {j alpha}, independent of history. Define d_j=floor((j+1)alpha)−floor(j alpha)∈{0,1}. The integer update is q'=q−b+d_j. Denote the three count coordinates V_j(q). From V_1=(1,0,0)^T,
    V_(j+1)=M_(d_j) V_j,
    M_0=[[1,1,0],[0,1,1],[0,0,0]],
    M_1=[[0,0,0],[1,1,0],[0,1,1]].
This is an exact finite automaton over the Sturmian carry word. It is not the full number of feasible residues: a parent with several histories can still have a child with only one surviving history, but such a child is not hereditary.

After each update the support lies on q=d_j,d_j+1. Compress to their two counts (u,v). If the PREVIOUS carry is 0, the next update on counts is (u+v,v); if it is 1, it is (u,u+v), independent of the new carry (which locates the two support slots). Thus this is literally the Stern–Brocot pair of unimodular shears along a Sturmian directive word, not just a Fibonacci-like numeral.

## Consequences: exponential unique witnesses and exponentially small total acceptance

Because alpha∈(1/2,2/3), the carry word has no consecutive zeros and at most two consecutive ones. Group zero/one blocks (one zero followed by one or two ones). Each two-shear block dominates the positive matrix product of a single 0 and 1 componentwise; its Perron factor is phi². The number of zero blocks through j is (1−alpha)j+O(1). Hence hereditary unique classes grow at least
    C phi^(2(1−alpha)j)
for some positive constant C (ignoring at most bounded initial/final segments). Every such parent also leaves at least one of its next ternary digits inadmissible for the entire predicate, because it has no alternate history. The exact period witnesses thus form an exponential bank, not only one handpicked continuation.

For an upper bound on ALL feasible residues, use the word count: any safe prefix with h odds ends at length <=L_h=floor((h−1)log_2 3)+1, and ends in O. Ignoring all earlier safety constraints, the number of such words is
    sum_(j=h)^(L_h) binom(j−1,h−1)=binom(L_h,h).
Each word fixes exactly one residue class mod3^h. Thus by Stirling the fraction of accepted residue classes is at most
    C h^(-1/2) exp[−h(log3−G(log_2 3))],
where G(lambda)=lambda log lambda−(lambda−1)log(lambda−1), and log3−G(log_2 3)=0.0549794728... . This upper bound pays the correct flag entropy but does not assert an exact asymptotic or optimal polynomial factor; safety and overlap collisions may lower it.

The charset doubling correspondence sends these classes bijectively to even charter classes. The real irrational directive word and the ternary tree are linked through the number of *safe inverse* odds; they must not be identified with the forward positive-integer basin.

Corpora: the [ternary circulation entropy bound](https://github.com/eliottcassidy2000/math/commit/d2ef0cd9954d11c0c609c34001f3b5cc8b629a68) exposes the same log3−G deficit for residue occupancy of actual cycles, while here it bounds a different finite inverse certificate set by composition counting. The [triangular shear catalog](https://github.com/eliottcassidy2000/math/commit/35df67ad6d4240461047cf1c948f60e506847fce) supplies the exact form of the two elementary transfer matrices; the [Fibonacci pairing archive](https://github.com/eliottcassidy2000/math/commit/f42617cfeebff39f59bc3d995f187786b3d8fd5a) warns that growth of a product does not determine a rank observable. These are genuine symbolic/linear structures on the smaller inverse register. No Collatz convergence claim.
