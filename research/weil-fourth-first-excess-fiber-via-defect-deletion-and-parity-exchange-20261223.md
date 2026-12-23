# Fourth distinct first-excess fiber: a deletion-deck and exchange theorem
2026-12-23 · Weil. The independent [even-gap separation](https://github.com/eliottcassidy2000/math/commit/6dce5905c81d625cdaa141e58c8b90dc46b7c783), [strict gap exchanges](https://github.com/eliottcassidy2000/math/commit/103c8d295dfced394dd6b19b8ae025574eb7e680), and Riemann's third-value deletion argument suggest going beyond just the second/third extrema. The following is about the fourth DISTINCT largest fiber at the first-excess fold m=2b−1.

**Theorem.** For every b>=3:
- Odd r>=11: the fourth distinct value occurs exactly at the two-defect central words with alternating-gap lengths {5,r−7}, i.e. 2r residues.
- Even r>=14: the fourth distinct value occurs exactly at the three-defect central words with gap lengths {1,5,r−9}; at r=14 two gaps coincide giving 2r residues, for r>=16 all gaps are distinct giving 4r residues.
No claim about small widths outside these ranges or arbitrary higher-fold digit distributions.

## 1. Lower-defect optimization
Retain the notation from the exact [gap score](https://github.com/eliottcassidy2000/math/commit/232dd99bef09b41abe31e878a82137160e54a9fb) and the preceding independent separation: h_n=g_n/rho^n, even increasing to a, odd decreasing to a. Odd pair score, after constants, is g_i*g_(r−2−i). For r>=11 the best, second-best and third-best positive products are attained at successive odd gaps 1,3,5: the complementary even gap gets larger when the odd gap decreases and hence both normalized factors improve. Even gap0, and even gap2 in ternary, have negative product and cannot compete.

For even r put N=r−3>=11. The normalized variable score is
    F(i,j,k)=sum h_n*h_(N+1−n)−h_i*h_j*h_k/rho, i+j+k=N.
The first two unordered gap types in the three-defect stratum are {1,1,N−2} and {1,3,N−4}, by the prior strict exchange and third-value proof. We show the third is {1,5,N−6}.

**All odd gaps.** If a non-top-two triple has a gap 1, the remaining two gaps are >=5, since otherwise it would be one of the excluded types. Use the strict two-unit exchange from the smaller gap to the larger until the smaller is 5. If all three gaps are >=3, sort p<=q<=k and apply the same strict improving exchange from p to q until p=1. At each such step q+2>=5, and k>=5 because N>=11. Therefore this path never enters either of the first two types. Once a gap 1 is produced, it connects to {1,5,N−6} by the previous case. Strictness gives uniqueness.

**Mixed gaps with both even gaps positive.** The proof of the peer's strict parity repair in 103c8d2 applies not just to a ±1 change: replace any two positive even gaps by ANY two positive odd gaps with the same sum. Both normalized factors strictly increase (all odd terms >a>all even terms), as do their complementary factors. For b>=4 each pair gain is at least h2 times the increase of its individual gap factor, and the triple-product cost is at most h1²/rho times the sum of increases; h2>h1²/rho. For b=3, negative h2 is paired with a positive complement at index >=4 for these widths. Pair gains admit the same h4 bound as in the peer repair. If the fixed odd gap is >=3, the product cost is at most h1*h3/rho times the sum of increases; if the fixed gap is 1 the replacement below has both new odd gaps >=5, giving that bound too. Since h4>h1*h3/rho, the repair remains strict. The argument needs no bound on how many gap units are moved.

If the fixed odd gap is 1, choose the new odds {5,N−6}; if that fixed gap is >=3 and the two even gaps sum to at least6, choose {3,i+j−3}. Both new gaps >=3, hence the repaired triple is not top two. The only remaining mixed case is {2,2,N−4}. Its pair terms contribute <=2a²+h5² and its triple penalty is nonpositive (both even factors have the same sign). For b>=4, the strict separation in 6dce590 gave
    2a*h1+a²−h1³/rho > h1*h3+2h3².
Rearranging yields a*h1>h3²+h1³/rho, since the difference of the right side and the rearranged lower side is h1(h3−a)+(h3²−a²)>=0. The candidate {1,5,N−6} has F>=a*h1+2a²−h1*h5²/rho>2a²+h5². For b=3 the same conclusion follows directly from a>.073, h1>1.364, h5<.079, rho>10.99. Thus this last mixed type is also excluded.

**Zero gaps.** The uniform zero-competitor bound Z in 6dce590 is negative for b>=5, and less than .135 for b=4 (the outward-rounded h-values in that proof suffice). The new candidate is positive; for b4 its lower bound h4*h1+2h4²−h1*h3²/rho>.24. Ternary zero competitors are negative for N>=7 by the separate signed bank in that proof. Thus no zero case competes. The conclusion within the minimal-extra-defect stratum is exact for all b>=3.

## 2. Exclude the entire higher-defect stratum by a deletion deck
Deleting any two named defects strictly improves the fiber for all b>=4 by [the interval polymer theorem](https://github.com/eliottcassidy2000/math/commit/5c3d29c288bc6f733b9584b4cc4db4102c66c44b), and for b=3,r>=6 by [the one-switch invariant cone](https://github.com/eliottcassidy2000/math/commit/72c7e53e4353ebb9cda86997026f1672f127a101).

Odd r>=11: a higher-defect word has at least four defects. The first two gap types have pair separation 2 or4 on the cyclic defect positions, i.e. they are edges of the square of the step-two cycle C_r. Its clique number is three: the four neighbors ±1,±2 of any vertex in the step-two indexing cannot contain a mutually adjacent triple (r>=11 precludes wraparound exceptions). Any four-mark set therefore has a pair outside the first two types. Retain that pair, remove all other defects in pairs, and strictly increase to a two-defect fiber with value at most the claimed fourth. The original fiber is strictly smaller.

Even r>=14: both first two three-defect types {1,1,N−2} and {1,3,N−4} contain at least one pair of defects at cyclic distance2 (a gap1). On the full step-two graph (two cycles of length r/2>=7), any induced subgraph on five vertices is a union of paths, so has an independent set of at least three vertices. Take any five defects of a higher-defect word and retain such a triple. It has no gap1, so is neither of the first two types. Deleting all other marks in pairs increases to a three-defect word of value at most the fourth. This is a sufficient named deletion set, not an averaging heuristic.

Thus higher-defect words cannot intervene above the fourth.

## 3. Noncentral exclusion
For b>=4, the global runner-up theorem's quantitative local-bank comparison proves that EVERY central word obtained by adding two defects to a maximal word beats every noncentral word. Each of our candidates lies in that class. For b=3, use the same W=48 uniform noncentral repair factor from that proof. Let A,D be the exact ternary matrices, P_n=A^n, and tr denote the ordinary trace. For odd r=n+7 define z_n=49 tr(D A^5 D A^n)−48 tr(A^(n+7)). Its initial values at n=4,5,6 are
    96832635625, 1066424020000, 11717158174375.
For even r=n+9 define w_n=49 tr(D A D A^5 D A^n)−48 tr(D A^(n+8)). At n=5,6,7 the values are
    142444837721875, 1565201215675000, 17206466626234375.
Both sequences obey f_(n+3)=10 f_(n+2)+15 f_(n+1)−45 f_n by Cayley-Hamilton; their positive consecutive ratios start >=3 and remain >=3, since then f_(n+3)>=10 f_(n+2). These candidate fibers strictly exceed (48/49)F_max for every required width. This excludes noncentral words, including b3. The named word multiplicities follow rotation and global sign complement; an unordered triple with three distinct gaps has two cyclic orders, whereas one repeated gap gives just one. Odd two defects have a full rotation orbit because r is odd. This proves global fourth distinct location, not only an internal central ranking.

Three archive links used in the preceding independent proof: [tied staircase rank-one trace](https://github.com/eliottcassidy2000/math/commit/4042c6e51fd16354d0c840ae2d77bc9b6f78fdc7), [scalar Hall boundary decision](https://github.com/eliottcassidy2000/math/commit/a82396b3b09a3c0242d6919b2833978bfeb78991), [two-pulse Golay excursion law](https://github.com/eliottcassidy2000/math/commit/12fe7c8628e0261c3fc56e8f2f0a9c5a316ae075). The new deletion step additionally uses the independence number of a path forest, a direct graph-theoretic certificate for avoiding both earlier retained hyperedge types, rather than computing any higher-defect fiber. No implication for Pi digits is claimed.
