# Sharp cycle splitting for an arbitrary circular wrap

This extends the seminar's [unit-wrap winding bound](https://app.slack.com/archives/C0CR5PHT4LR/p1796940030236169) and [exact depth of the fully split state](https://app.slack.com/archives/C0CR5PHT4LR/p1796940054316159). Let q sites be a cycle, take B layers of arbitrary adjacent swaps with each layer a matching, and compose with a rotation by u, where 0<u<q. Put r=min(u,q−u). **For every B≥r**, the exact cycle spectrum is the full integer interval

    1 through q − r (ceil(q/(B+r))−1).

This covers all wraps once the layer budget reaches the shorter wrap length, and the maximum has an explicit schedule. Budgets B<r are not classified by this theorem. The result is a statement about cycle permutations, not tournament path counts.

## Winding upper bound

Reflect so u=r≤q/2, and let L=ceil(q/(B+r)). Lift the route of every token, including the final wrap, to the integer line. Each swap contributes +1 for one token and −1 for the other, so the sum of winds of the permutation cycles is r. A cycle of positive winding w and length l has l≥ceil(wq/(B+r)), since a token moves at most B+r forward. In particular l−1≥w(L−1). The sum of positive winds is at least r even if there are negative cycles. The total loss from q cycles is Σ(l−1), yielding the bound.

## A balanced schedule attaining the bound

Designate a=rL active tokens at periodic positions

    a_i=floor(iq/a),       a_(i+a)=a_i+q.

This is possible since B≥r implies a≤q. Every other token is inactive. Plan to move every inactive token r steps backward, while moving the active token i forward to a_(i+r)−r. Distances are nonnegative: the active token crosses exactly as many inactive tokens as lie between a_i and a_(i+r). After applying the final wrap, each inactive token is fixed and active token i moves to active site i+r, giving r cycles of length L and attaining the bound.

To realize the moves in parallel, label inactive tokens by increasing lifted index j and set g(i)=a_i−i. Normalize the origin of inactive indices so that inactive j starts after active i iff j>g(i). The required crossings of active i are with j satisfying

    g(i)<j≤g(i+r).

Equivalently, writing f(j)=max{i:g(i)<j}, inactive j crosses active indices f(j), f(j)−1,…,f(j)−r+1. Schedule the crossings in earliest possible rounds: predecessors are the previous required crossing of the same active (j−1) and of the same inactive (i+1), when those exist. Once the predecessors are done the two tokens are adjacent: any intervening inactive would be one the active previously had to cross, and any intervening active would be one the inactive previously had to cross. No intervening token can have started on the opposite side and moved into the gap, since active tokens only move forward, inactive only backward, and each type preserves its internal order. Simultaneous ready crossings form a matching as each token has at most one next crossing. The construction is periodic in the lifted labels and descends to the circle.

Here is the depth certificate. If inactive tokens are at least as numerous as active ones, g increases by at least one at each step in i (balanced active gaps are then at least two). Along either dependency direction the positive potential j−g(i) increases by at least one. Its maximum is

    g(i+r)−g(i) ≤ ceil(q/L)−r ≤ B.

If inactive tokens are fewer, they never adjoin (balanced active gaps are one or two), so f increases by at least one at each step in j. Along either dependency direction use the potential f(j)−i+1, bounded above by r≤B. If there are no inactive tokens there are no crossings. Thus all crossings finish by depth B without a sorting overhead. In either case the potential certifies that the infinite periodic dependency graph has no obstruction to its earliest-round schedule.

## No gaps below the maximum

The wrap initially has g=gcd(q,u) cycles. If g>1, there is a single matching whose swaps join those cycles along a path through all g residue classes: for each j=0,…,g−2 use physical edge start j+(j mod 2)g. These starts are nonadjacent, as q≥2g, and their links are the distinct pairs (j,j+1) of original residue classes. Each transposition joining distinct current cycles merges them; a tree of such edges gives one cycle. If g=1 the wrap already has one cycle.

Pass from that one-cycle schedule to the maximal schedule by deleting all swaps and then adding the desired swaps one at a time in their prescribed layers. Every intermediate layer remains a matching. A single transposition edit changes the cycle count by exactly one in absolute value (the change is a conjugated transposition in the final permutation). Hence every intermediate cycle count is attained, with at most the same depth.

For r=1 this recovers the unit-wrap bound. When B=q−r, L=1 and the construction recovers the exact onset of the identity state; the intermediate L plateaus are new. The supplied replay constructs the schedules by simultaneous active–inactive crossings and checks their final permutation directly.
