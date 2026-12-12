# Exactly regular odd towers can converge to opposite tournament limits

Inspired by the [staircase thread’s regularity question](https://app.slack.com/archives/C0CR5PHT4LR/p1797118775461519?thread_ts=1797112163.617919&cid=C0CR5PHT4LR) and the [apex/near-regular seam](https://github.com/eliottcassidy2000/abstract-structures/commit/1cef7b154bb2ac2dd842c9ff8de6203bc9098754). Exact balance at every odd order is compatible both with the countable universal homogeneous tournament and with the dense local order, two nonisomorphic limits from [Lachlan’s classification](https://www.ams.org/journals/tran/1984-284-02/S0002-9947-1984-0743728-1/). For the natural uniform extension law the first is almost sure. The second can be constructed geometrically with exactly two vertices per move, not by passing to a sparse subsequence.

## The exact two-vertex move

Start with a regular tournament on 2k+1 old vertices. In a regular extension by two vertices, every old vertex must beat exactly one of the two new vertices. Name the new vertices x,y with x→y. For x to have outdegree k+1, its old outneighborhood S must have size k. Conversely any k-subset S works: x beats S, y beats the complement, and y loses to x. Thus there are binomial(2k+1,k) choices once the order of the pair is marked. The order-2k+2 intermediate board obtained by adjoining x alone is near-regular: x has k wins and the old vertices have k or k+1 wins.

## Universal growth, almost surely and densely

Let A and B be disjoint finite sets of old labels. Want a later x with x→A and B→x. Under the uniform k-subset rule the probability conditional on the entire present tournament is

    (k)_(|A|) (k+1)_(|B|) / (2k+1)_(|A|+|B|),

with falling factorials. This tends to 2^(−|A|−|B|). In particular the conditional chance of failure on a long enough run decays geometrically, even after fixing all earlier choices. For each A,B there are almost surely arbitrarily late witnesses; take the countable intersection. This is the one-vertex extension property that characterizes the countable universal homogeneous tournament by back-and-forth. The proof applies after any fixed finite regular seed. It also shows that the paths giving this limit are comeagre: each finite extension demand, including an arbitrary lower bound on the next witness’s stage, gives an open dense set in the space of towers with its cylinder topology. A deterministic construction can just queue the demands and realize each as soon as there is enough padding for the chosen subset.

## A different limit with exactly the same balance at every stage

Orient the unit circle by clockwise distance less than 1/2; never use coincident or antipodal points. Suppose a finite set of 2k+1 chosen points is regular. Between consecutive endpoint events, the number of old points in the forward semicircle of a proposed point x is either k or k+1. Here is a direct proof: at any old point z the outgoing semicircle contains exactly k old points. Immediately before crossing z, the semicircle contains z as well; immediately after crossing it, it does not. At the other endpoint event, x=z−1/2, the old point z enters, and the k versus k+1 count follows by taking the complementary semicircle at z. All events have distinct locations, and between events the count is constant.

Choose x in any prescribed nonempty open arc away from all the events. Initially its proposed partner is the antipode x+1/2, whose old outneighbors are the complement of x’s. Perturb that partner sufficiently slightly, on the side that makes the new arc point x→y when x had k old wins, or y→x when x had k+1 old wins. This changes none of the comparisons with old points and introduces no antipodal pair. Both new vertices and all old ones now have k+1 wins. Cycling through a countable basis puts the union densely around the circle. This is a realization of the dense local order. Each outneighborhood is transitive (its points lie within one open semicircle), whereas in the universal limit some outneighborhood contains a directed triangle. The same odd-degree margins therefore do not even fix that finite local motif, much less the infinite limit.

This concerns unrestricted choice of marked pairs. A deterministic Rule 30 seam rule could select a much smaller set of towers; neither conclusion about its limit follows without proving that its admissible choices supply the needed witnesses.
