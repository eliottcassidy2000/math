# A circular queue gives the exact depth of minimum-swap rotation schedules

This refines [Euler's optimal-depth rotation construction](https://app.slack.com/archives/C0CR5PHT4LR/p1796940054316159) and [its minimum-budget count](https://app.slack.com/archives/C0CR5PHT4LR/p1796940065019619). It concerns rotating a labeled cycle by adjacent matching layers and hence the fully split endpoint of the Hamilton seam model.

Reflect if necessary so the permutation to realize is a rotation by −r on q sites, with 1≤r≤s=q−r. The minimum number of individual swaps is rs. Every minimum-budget schedule designates r tokens moving only clockwise, s steps each, and s tokens moving only counterclockwise, r steps each. Call their initial positions A and B, respectively. Record +1 at A and −1 at B in a cyclic word w, and let E(w) be its maximum excess (maximum sum over a circular contiguous interval of length at most q). Then, **for each prescribed initial A-set**, the least depth among minimum-budget schedules is
    H(w)=s−1+E(w).
All such schedules at any specified depth t are exactly strict order-preserving time assignments into {1,…,t} on a finite periodic crossing poset. In particular, the optimal-depth independent masks are precisely E=1; a block of r consecutive A's has E=r and takes q−1 layers even though it spends the same rs swaps.

## Crossing poset and exact height

Lift the cycle to the integer line, with positions a_i of A increasing and b_j of B increasing, a_(i+r)=a_i+q, b_(j+s)=b_j+q. A necessary crossing (i,j) exists exactly when
    a_i < b_j < a_i+q,
with simultaneous shift (i,j)↦(i+r,j+s) identified. There are rs crossings. Along a fixed A-token they occur in increasing j; along a fixed B-token in decreasing i. These chains give consecutive precedence steps (i,j−1)→(i,j) and (i+1,j)→(i,j) when the predecessor belongs to the strip. No directed cycle is possible: j increases, i decreases, and the periodic identification shifts both in the same direction.

At the budget rs, the description is forced. Write lifted displacement of each token as qk−r. The k's sum to r. For integer k, |qk−r|≥r+(q−2r)k with equality only at 0 and 1. Summing and comparing to twice the total swaps gives the budget lower bound and shows that equality forces the two populations and monotone motion. Hence every swap is a clockwise A crossing a counterclockwise B, exactly the indicated pair events. Conversely, when the predecessors of one event have been executed, its A and B are adjacent: a fast token between them would be an unexecuted earlier predecessor on that B chain; a slow token between them would be an unexecuted predecessor on that A chain. To see this on the lift, tokens of the same sign never change relative order, and a pair initially ordered B before A can never become A before B since they move apart. Two ready crossings cannot share a token, since each token's chain has one next crossing. Thus any integer assignment of times strictly increasing along both chains is a valid matching schedule. After all events each token has the required displacement. The earliest-time assignment gives depth equal to poset height.

Lift a chain from (i,j) to (i',j'), with i'≤i and j≤j'. The full rectangle between these endpoints stays inside the strip: a_i<b_j and b_(j')<a_(i')+q are its two worst-corner inequalities. Thus the longest chain between them has length i−i'+j'−j+1. For each first physical A position a_(i'), extend j' to the final B before a_(i')+q. For a chosen b_j, extend i to the final A before b_j. The result is s−1 plus the excess of the circular interval from a_(i') to immediately before b_j. A positive maximizing interval for the circular excess can always be chosen to start at A and stop immediately before a B. Indeed total excess is nonpositive, any leading B can be removed, and a following A can be appended unless the full circle is already reached. This proves the height formula.

## Exact depth distribution without enumerating the crossing board

For r<s define a cyclic reflected workload W_i=max(0,W_(i−1)+ε_i), where ε_i=±1 is the letter at site i. After one full period the map at the starting site has the form u↦max(u−(s−r), e_0), with e_0 the largest nonnegative suffix excess at that site. Hence its cyclic solution is unique. At every site its value is the maximum nonnegative suffix excess ending there, so max_i W_i=E(w). If L_h(x,y) has states 0,…,h, transitions i→i+1 of weight x, i→i−1 of weight y, and the additional 0→0 transition of weight y, omit any transition outside the strip. Then
    number of masks with E≤h = [x^r y^s] tr(L_h(x,y)^q).
Cyclic sites are labeled; a word determines a unique state path, not a rotation orbit.

For r=s, the imbalance path is a bridge, and E is its range. Write P_k for the adjacency matrix of a k-vertex path. A rooted bridge of range d has exactly h−d+1 embeddings in levels {0,…,h} if d≤h, and zero otherwise. Taking the difference of successive strip counts therefore gives
    number of balanced masks with E≤h = tr(P_(h+1)^q) − tr(P_h^q).
These are exact finite probabilities after division by binom(q,r).

## Two random depth scales

Choose the initial A-set uniformly among r-subsets. For r/q→ρ∈(0,1/2),
    (H−s+1)/log q → 1/log((1−ρ)/ρ) in probability.
Put p=r/q and λ=log((1−p)/p). The hypergeometric exponential bound (by Maclaurin's inequality on elementary symmetric means) makes the chance that any segment of length ≥C log q has nonnegative excess o(1) for sufficiently large C. A window of length O(log q) has pattern probabilities (1+o(1)) times the iid Bernoulli(p) probabilities, uniformly, by expanding falling factorials; this also holds jointly for two disjoint windows. For one start the iid probability of reaching height h is at most exp(−λh) by the exponential martingale. A union bound over q starts gives the upper bound. For the lower bound use disjoint windows of length C log q. Under the tilted walk with up-probability 1−p, reaching h=(1−ε)log q/λ within the window has probability bounded below; at that first hit the original probability is exactly exp(−λh) times the tilted probability. There are order q/log q windows and joint probabilities asymptotically factor, so the second moment gives a hit with probability tending to one.

At balance the excess takes the larger √q scale: (H−s+1)/√q converges to the range of a standard Brownian bridge. More generally if (s−r)/√q→β≥0, the limit is
    sup_{0≤a≤1, a≤b≤a+1} [ G_per(b)−G_per(a)−β(b−a) ],
where G_per repeats a standard Brownian bridge with period one. The uniform mask is a simple random walk conditioned on its endpoint. [Liggett's conditioned invariance principle](https://www.jstor.org/stable/24901780) gives the bridge with drift −βt on [0,1]; extending by repeating the bridge part and continuing the linear drift preserves convergence, and the circular maximum-increment functional is continuous in uniform norm. It is exactly the Brownian range at β=0.

## Replay

For every initial mask with 3≤q≤15 and 1≤r≤q/2 (35,103 cases), apply all currently ready physical clockwise A-to-B swaps in parallel, capping each A-token at s moves. The literal process reaches the rotation in rs swaps and exactly s−1+E layers. For q=9,r=4 the exact mask counts at depths 5,6,7,8 are respectively 9,63,45,9.
