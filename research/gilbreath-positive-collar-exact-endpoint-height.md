# Exact endpoint height of a positive Gilbreath collar

Fix k≥1 original entries and extend to width n>k, preserving the whole prefix subtriangle and requiring strictly increasing comparisons everywhere else, as in the [positive collar construction](https://github.com/eliottcassidy2000/math/blob/ed1a97d08388f2752192c9c3d93792881765325a/research/gilbreath-pinned-prefix-positive-collar.md). Put h=n−k. Let b_t be the rightmost pinned entry of row t for t<k. For t≥k let c_t>0 be the freely chosen first entry of row t, including the apex c_{n−1}.

The last top entry is **exactly**

    Σ_(0≤t<k) binom(h+t−1,t) b_t
      + Σ_(k≤t<n) binom(n−1,t) c_t.

For one append this is b_0+…+b_(k−1)+apex, the [exact last-entry threshold](https://github.com/eliottcassidy2000/math/blob/ea572a1fa954e2e4b054ada230c28089b432c8a7/research/gilbreath-pinned-prefix-exact-last-coordinate-collar.md). For a prescribed residue pattern and apex, the smallest endpoint is achieved by taking every other c_t to be its least positive residue representative. All coefficients are positive; these choices are necessary and sufficient for minimizing height, not just a greedy upper bound. If all original top values are increasing, the endpoint is the maximum of the entire triangle: every later value is an absolute difference of nonnegative earlier values and cannot increase the maximum.

## Proof

Starting at the last top entry in coordinates (t,i)=(0,n−1), use the positive-comparison recursion X(t,i)=X(t,i−1)+X(t+1,i−1) outside the pinned triangle until first reaching one of the named boundary values. A horizontal move decreases t+i by one, and a diagonal move leaves it unchanged. For b_t the last move must be the h-th horizontal move. Before it there are h−1 horizontal moves and t diagonal moves, giving binom(h+t−1,t). For c_t with t≥k, there are n−1 moves total and t of them are diagonal. The total number of horizontal moves is n−1−t<h, so no such path encounters the pinned boundary. Thus all binom(n−1,t) paths count. These endpoints exhaust the dependency paths.

A fixed k and growing n force the last top entry to be at least 2^(n−1)−Σ_(t<k)binom(n−1,t), even without residue restrictions, because each free c_t is at least one and all pinned values are nonnegative. The ambiguity therefore persists for each finite width but this particular all-increasing collar cannot fit an endpoint bound subexponential in n for a fixed pinned prefix. It says nothing about mixed-sign collars at prime growth scales.

The coefficient formula was independently checked on 1,500 integer reconstructions, all widths 2–25, all nonempty proper prefix lengths, and moduli 1,2,3,5,19.
