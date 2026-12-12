# Exact regularity threshold for clocks with two odd cycle lengths

Use the [marked cycle-flow dictionary](./riemann_three_odd_clocks_regular_tournament_flow_20261212.md). Suppose a permutation has m>0 cycles of odd length a and k>0 cycles of odd length b, and n=ma+kb is odd. Rename the two lengths so that m is even and k is odd. No assumption that a<b. Put g=gcd(a,b). Then the clock fixes a regular tournament **if and only if**

    b/g ≤ a m/2.

This includes length 1 (fixed vertices). It reduces to the known three-cycle capacity test when m=2, k=1 but is not the global minimum-pair capacity bound for larger m.

## Proof

Divide flows within the a-block by a. The internal pair variables are odd integers between −a and a. Each cross pair has aggregate flow lcm(a,b) times an odd integer between −g and g. Let w_i be the internal net outgoing imbalance of a-block vertex i in the divided chart. All w_i are odd because there are an odd number m−1 of internal terms. Regularity makes every w_i divisible by q=b/g. Thus no w_i vanishes, each has magnitude ≥q, and their sum is zero. The larger sign group has size r≥m/2. Summing there gives magnitude ≥rq, while at most r(m−r) internal pairs cross this cut, each of capacity a. Hence q≤a(m−r)≤am/2.

Conversely seek w_i=q on half the a-block vertices and −q on the other half. Model each internal pair as a parallel edges: choosing a winning endpoint for each edge produces exactly one allowed signed internal value. The requested outdegrees d_i=(a(m−1)+w_i)/2 are integers and sum to the number of edge copies. For any s-vertex subset S, the sum of its requested imbalances has absolute value at most q·min(s,m−s), at most a s(m−s) by the hypothesis. It follows that its sum of requested degrees is at least a binom(s,2). Hall matching now assigns each edge copy to one winning endpoint, with d_i available slots at i: any set of edge copies has all endpoints in some S and its size is at most a binom(|S|,2). This realizes the requested w_i.

Across blocks, use only the allowed values s_ij=±1 in the lcm-normalized chart. Choose a sign vector on the k columns summing to −1 for every +q row, and its negative for every −q row. Each column cancels, and each a-row cancels because lcm(a,b)=aq. Inside the b-block choose any regular orientation on the odd number k of quotient vertices, with signed values ±1. All aggregate flows balance, so the corresponding invariant orientation is regular.

## The exact cost of padding one moving cycle by fixed sites

Take exactly one odd cycle of length b≥3 and at least one fixed site, with odd total size. Since a=1 the criterion is m≥2b fixed sites. With one 27-cycle the smallest such regular carrier therefore has **81** sites: 27 moving, 54 fixed. With zero fixed sites the original odd cycle already works. If instead two moving 27-cycles are allowed, a single fixed site suffices, giving 55 sites. These are different padding choices, and the costs are exact for the stated choices.

At m=2b and k=1 there are exactly

    binom(2b,b) × R_b² × 2^((b−1)/2)

regular invariant tournaments, where R_b denotes the number of labeled regular tournaments on b vertices. Indeed the cut inequality is tight, forcing b positive and b negative fixed vertices, imbalance exactly ±b, and every fixed-to-fixed arc crossing that cut pointing from the positive group to the negative one. Each half must be internally regular. Its arcs to the moving cycle are forced. The odd moving cycle retains its independent circulant choices. At b=3 this gives 160, and the binomial choice is for a specified positive half so there is no factor of two to remove.

With genuine cycles only, the same rule gives the first way to balance one length-27 cycle using any positive number of length-3 cycles: six are necessary and sufficient (45 sites total). The global least-pair-capacity sufficient bound would incorrectly rule out all numbers of short cycles if treated as necessary.

Archive draws: degree-balance of antipodal Frobenius errors (an even block must absorb a second constraint), Hall resources in frozen seams (convert weighted choices to matching slots), and the marked-apex clock count (a fixed site is an active boundary choice, not a passive site). This does not fix the simultaneous shared-orientation minimax problem; only invariance under one permutation is imposed.
