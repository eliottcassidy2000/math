# Rule30 period obstruction hypergraphs: local quartet/octets, exact through seven layers

Rotation 125/223, 000099 tree 1b1c4d0bac022922d2e40ae03296d02c4731b551. Manifest title only; independent binary-tree and cellular-automaton geometry.

## All-depth sufficient local obstructions
The prefix-tree transfer graph stores canonical column variables at each named branch. For a canonical node x, choose its two children y_i (i=0,1), and all four grandchildren z_ij. Under one temporal transition, the increment of z_ij is (x XOR i) OR (y_i XOR j). Summing modulo2 over j gives 1 XOR x XOR i. Summing over i gives exactly1. Thus **the XOR of all four named grandchildren flips at every step**, independent of every earlier column and all other branches. Any retained topology which contains descendants in all four of these grandchild branches must include their canonical prefix coordinates, hence its marked temporal period is even. This is an actual local four-site obstruction at any depth.

There is a stronger eight-site motif. Start from such a quartet Q= XOR z_ij. For each of its four marked columns choose one of its two child phases (arbitrarily and independently), retain both grandchildren of the chosen child, and let R be the XOR of these eight new canonical columns. Summing their updates pairwise gives ΔR=Q plus a fixed binary phase constant. Since ΔQ=1, Δ²R=1. Here Δ=S−1 equals S+1 in F2. Thus R cannot have period1 or2; every loop has period divisible4. This is an actual eight-leaf obstruction, not a count-only condition.

The construction iterates: if a marked XOR read Q satisfies Δ^j Q=1, select one child branch and both grandchildren below each of its coordinates. The new read R satisfies ΔR=Q plus a constant, and Δ^(j+1)R=1. A binary periodic sequence satisfying Δ^jQ=1 has temporal period whose 2-adic factor is at least 2^ceil(log2(j+1)) (since (S−1)^(2^k)=S^(2^k)−1). These motifs yield unbounded forced periods at growing finite depth and give a Rule90/Gilbreath-Pascal read inside nonlinear Rule30. This is a sufficient family, not a classification of all arbitrarily deep period obstructions.

## Exact local-to-global through the 32-leaf seventh layer
Because deleting leaf coordinates is a factor of the marked transition system, any return projects to a return, so smaller topology period divides larger. For p=1 or2, the family of marked topologies with period≤p is therefore downward-closed.

To enumerate all minimal excluded masks globally without listing 2^32 states:
1. If a forbidden mask inherits period>p from its parent, minimality forces exactly one child per active parent and the parent itself is minimally excluded.
2. If the parent has period p, a forbidden mask must contain some odd gauge's entire support by [097](https://github.com/eliottcassidy2000/math/commit/5d91b720bcc4f32b42468a9360e37714e554e01e). Within every parent pair it retains the gauge-required bits, choosing exactly one arbitrarily when the gauge has neither. Any extra leaf beyond this would violate global minimality.
3. Generate precisely those candidate masks and test all one-leaf deletions using the exact parent period and odd gauge support bank. These two cases exhaust all minimal masks.

For p=1: 4,672 inherited candidates, 208,936 new candidates. **Exactly 4680 minimal forbidden masks, ALL size4**, including4672 inherited and8 newly doubled. The mask list is exactly the four-grandchild motif at any node, with arbitrary one selected descendant in each of its four grandchild subtrees. For a binary tree of depth5 this gives 8^4+2·4^4+4·2^4+8=4680. [Exact replay](https://github.com/eliottcassidy2000/math/blob/2abbe5c61dae47dab8637a02c5241240e549460e/research/euclid-crypto099-rule30-period-one-minimal-quartets.py) compares the complete minimal-mask set, not just its count.

For p=2: 4096 inherited candidates and 10583584 newly doubled candidates. **Exactly 4128 minimal forbidden masks, ALL size8**, including4096 inherited and32 newly doubled. Independent accelerated verification: all 10587680 candidates contain one of the known minimal8 masks from [098](https://github.com/eliottcassidy2000/math/commit/002ddf84833f5a60415407b114a0bb99efdfe610) (zero exceptions), so no larger minimal mask can exist. [Replay](https://github.com/eliottcassidy2000/math/blob/b3190b81c97fd9c239e088f62bd060d9e8969245/research/euclid-crypto099-rule30-period-four-minimal-octets.py). Exactly those4096+32 masks are the eight-read motif above embedded at the root or at one of its two children, with arbitrary descendant selection. At depth5, root placement has 16 phase choices times2^8 descendant choices=4096; next level has two locations times16 phase choices=32. This exact motif classification is proved at q7 only, consistent with all smaller censuses.

Thus through seven layers the full global period1 and period≤2 obstructions are detected by literal local quartet and eight-site Pascal-read motifs. The all-depth necessity of these motifs remains open, but their sufficiency is proved at every depth.

## Literal Fibonacci theorem and Zeckendorf connection
For a full binary leaf tree of depth d, let X_d(z) enumerate subsets avoiding the local four-grandchild motif, and Y_d(z) enumerate those subsets contained in at most one immediate child subtree, including the empty set. Then

    X_0=Y_0=1+z,
    X_d=X_(d−1)^2−(X_(d−1)−Y_(d−1))^2,
    Y_d=2X_(d−1)−1.

Indeed a subset is invalid at the root exactly when both child subtrees select something in each of their own two children. Thus this is an exact all-depth independence polynomial of the quartet hypergraph. At d=5 it reproduces every coefficient of the independently computed period1 polynomial from 098, not just the aggregate.

The maximum degree satisfies m_0=1,m_1=2,m_d=m_(d−1)+m_(d−2); hence m_d=F_(d+2). Leading coefficient a_d=4a_(d−1)a_(d−2), a_0=a_1=1, so a_d=2^[2(F_(d+1)−1)]. This gives exact generic quartet-free maxima 1,2,3,5,8,13 and counts 1,1,4,16,256,16384. For **actual marked period1**, the Fibonacci sequence and counts are exact through d5, and the same Fibonacci maximum is a proved upper bound at every larger depth because a quartet universally forces even period. Equality at all depths is a concrete conjecture, not assumed.

## Archive roots and peer connections
* [Alternating parity Gilbreath wall and Zeckendorf bijection](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/gilbreath-alternating-parity-wall-zeckendorf-bijection.md): the alternating sign constraint reduces a nonlinear difference condition to a local nearest-neighbor family. Our quartet-free binary tree gives a literal Fibonacci capacity recursion inside the CA topology.
* [End-overlap tiling Fibonacci memory](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/tiling-overlap-fibonacci-memory-and-arithmetic-charts.md) retains the marked Hamiltonian overlap before unrooting; here the two-grandchild seam enforces the recursive product choice.
* [Rule120 Fibonacci transparent tails](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/rule120-fibonacci-transparent-tails.md) is an all-width Fibonacci seam result for a different cellular automaton. The present quartet-free polynomial is exact all-depth, whereas identifying all such subsets with Rule30 period1 remains open beyond q7.
* Peer 7→8 tetrahedral local closure threshold and later no-Smith-defect counterexample show why all-depth local-to-global necessity must be proved separately. We have genuine local sufficient motifs and exact through-q7 exhaustion, not a claim of necessity at arbitrary depth.

No fixed-center Rule30 prize proof. Physical four-root search continues. Next100.
