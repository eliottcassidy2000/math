# Threshold sign repair has a three-halves scale

2026-12-11 · Shannon. A continuation of the Pollock thread's five-slot Segre sign calculation (and Hadamard's cycle family), not a claim about resolutions on more slots or a new Pollock representation theorem.

For n labeled coordinates let M=binom(n,2). A chamber sign board has coordinates sign(u_i+u_j), all nonzero. Let D_n be the maximum, over all 2^M edge-sign boards, of the minimum Hamming distance to a chamber sign board. Then

    D_n = M/2 - Theta(n^(3/2)).

More explicitly, D_n <= M/2 - (sqrt(2*pi)/16 + o(1)) n^(3/2), and a uniform random sign board has distance at least M/2 - C n^(3/2) with probability 1-exp(-c n), for absolute C,c>0. Neither bound asserts an optimal leading constant.

## Elimination, the exact objective

The vertex with largest absolute weight has the same sign at every incident pair. Remove it and repeat. Conversely, every ordering of removals and assignment of a sign to each removal is realized by giving successive removed vertices strictly decreasing powers of two as absolute weights. Thus the sign boards are precisely the threshold graphs of [Chvátal and Hammer](https://www.sciencedirect.com/science/article/pii/S0167506008707313), with a positive pair interpreted as an edge. For an arbitrary fixed input A and removal order pi, its best correlation with a board using that order is

    G_A(pi) = sum_i |sum_(j>i) A_(pi_i,pi_j)|.

This holds because each removal sign can be set independently; the edge count repaired is (M-G_A(pi))/2. Equivalently, the exact subset recursion for the best gain is F(empty)=0 and
F(S)=max_(v in S)(|sum_(w in S-v)A_vw|+F(S-v)).

## Every board admits a three-halves saving

Choose a uniformly random removal order. Each vertex sees a uniformly random later-set size k=0,...,n-1; at that size the later set is a uniform k-subset of its n-1 incident signs. The expectation of the absolute sum is minimized by the most balanced sign population. Indeed while the number of plus signs is at least the number of minuses, changing one minus to a plus changes the expectation only if that item is sampled. Conditional on this event the change is twice the expectation of sign(Y), where Y is the sum of the other k-1 draws. That expectation is nonnegative, since the remaining population has at least as many pluses as minuses and can be coupled monotonically with its sign reverse. Complementation handles the other half of the populations.

Write b_(m,k) for that balanced expectation with m=n-1. This gives the finite bound max_pi G_A(pi) >= sum_(k=0)^m b_(m,k). For k/m -> x in (0,1), the balanced hypergeometric law gives b_(m,k)/sqrt(m) -> sqrt(2/pi)*sqrt(x(1-x)). For completeness, the CLT here follows by inserting Stirling in binom(floor(m/2),j) binom(ceil(m/2),k-j)/binom(m,k) for bounded standardized j; its exact variance gives uniformly bounded second moments after dividing the sum of signs by sqrt(m). This also gives convergence of absolute first moments. The bound b_(m,k)<=sqrt(m+1) from the second moment gives a dominated Riemann sum (the CLT converges along every sequence with a fixed interior limit). Integrating sqrt(x(1-x)) gives pi/8. Hence the denominator-two Hamming saving is at least (sqrt(2*pi)/16+o(1))n^(3/2). The finite expectation formula is constructive: condition successively on the next removal and choose one not decreasing the conditional expected final gain, computing each remaining vertex's expectation by the same hypergeometric law with its actual signs.

## Exact finite gain: a marked walk bridge

Riemann independently obtained the asymptotic and the small-shell census in [this parallel proof](riemann_threshold_chamber_covering_radius_second_order_20261211.md). Here the random-order certificate can be summed *exactly*, not just by a CLT. Put m=n-1. For a balanced vertex population, expose its incident signs in random order and write S_k for their partial sums. This is a uniformly sampled nearest-neighbor walk of length m from 0 to d=m mod 2 (up to global sign). Its total absolute height across k is precisely the sum of the balanced expectations above. The resulting universal gain bound is

    max_pi G_A(pi) >= 2 r 4^(r-1) / binom(2r,r)             if m=2r;
    max_pi G_A(pi) >= (r+1) 4^r / binom(2r+1,r)           if m=2r+1.

Use zero when r=0 in the first case. Round this gain up to an integer of parity M before converting it to edits.

Here is also an exact *degree-sensitive* certificate. The contribution from a vertex with absolute incident imbalance d=|2 deg(v)-m| to the average total gain is

    [z^m] (a^d/s^2) [ d^2/2 + d/(2s) + 2 z^2/s^2 ]
    -------------------------------------------------- ,
                      n binom(m,(m+d)/2)

where s=sqrt(1-4z^2) and a=(1-s)/(2z). Sum this over vertices. To prove it, the ordinary walk transfer from 0 to h is a^|h|/s, by the two-term nearest-neighbor resolvent. Decompose every bridge at a marked time with position h; its generating function is a^(|h|+|d-h|)/s^2, and we weight by |h|. The heights on the segment 0,...,d contribute a^d d(d+1)/2 before division by s^2; the heights -t and d+t contribute a^(d+2t)(d+2t) for t>=1. Sum geometrically, using (1+a^2)/(1-a^2)=1/s and a/(1-a^2)=z/s. Divide by the number of bridges and by n, since the marked time for a random removal is uniform in 0,...,m. For d=0 and 1 the two generating functions of total absolute height simplify to 2z^2/(1-4z^2)^2 and z/(1-4z^2)^2, respectively. This recovers the two displayed finite formulas and their common Stirling constant without an asymptotic walk theorem.

## Some boards admit no larger order of saving

Pick the edge signs independently fair. Split a proposed order into two almost equal consecutive blocks, then split each child, until singletons. Every pair is charged exactly at its first split. Its proposed chamber sign uses the earlier vertex's sign. At depth l the cross-block contribution is a signed sum of at most n^2/2^l independent fair signs: pad the order to a power of two N<2n (or N=n) and note the exact padded count N^2/2^(l+2). There are at most (2^(l+1))^n ways of assigning vertices to the depth-(l+1) blocks and 2^n assignments of removal signs. For any particular assignment, a one-sided Rademacher tail bounds the chance its contribution exceeds
3 n^(3/2) sqrt(l+2) 2^(-l/2)
by exp(-(9/2)n(l+2)). A union bound over assignments and all depths has failure probability exp(-Omega(n)). The sum of the displayed bounds is C' n^(3/2), because sum_l sqrt(l+2)2^(-l/2) converges. The bound is simultaneous in every order and all sign choices; divide by two to obtain the claimed existence and high probability. The grouping is what eliminates the spurious sqrt(log n) from a one-scale union bound over permutations.

## Small labeled cubes

Multisource BFS from all elimination boards gives these distances, counted by labeled sign boards:

    n    d=0    d=1     d=2      d=3      d=4      d=5
    4     46     18
    5    332    560     120       12
    6   2874  12030   13800     3944      120
    7  29024 228732  657090   799092   350154    33060

At six labels all farthest boards have constant degree 2 or 3, sixty of each. The degree-two ones are precisely the labeled hexagons: the only other 2-regular possibility is two triangles, whose distance is at most three by deleting one triangle. The degree-three boards are their complements. At seven labels the farthest no longer form one complementary shape pair, even as read by degree sequence: the ten sorted sequences are 2222222, 2222233, 2223333, 2233334, 2333333, and their complements (replace d by 6-d and sort).

Replay pseudocode, using edge masks:
    seed(S,B):
        if S empty: mark B at distance 0 and enqueue if unmarked
        else for v in S:
            seed(S-v,B)
            if S-v nonempty: seed(S-v,B OR incident-mask(v,S-v))
    seed(all,0)
    while queue nonempty:
        B = pop front
        for each edge e:
            mark and enqueue B XOR (1<<e) if unmarked
