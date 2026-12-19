# Exact loss in Hadamard's margin-four exact-cover bank

In [Hadamard's construction](https://github.com/eliottcassidy2000/math/blob/5cbcaf2950f17a524b1e9abe2c7fe60eab65669b/research/moonshine-wired-polarization-zero-loss-np-complete.md),
assign each of the 3q element legs to one incident named triple. Let a,b,c
be the numbers of rows receiving respectively one, two, three elements,
and put s=a+b+c-q. With this assignment frozen, the exact *minimum
binary valuation* after placing the universal legs is max(s,a). Thus
minimizing max(s,a) over the element assignments gives the full optimum.

Proof. A size-four leg of valuation zero is unsplit and fills an
element-free row. Thus the number j of split size-four legs is at least s.
Each split size-four leg costs 1 plus half the number of its odd entries:
the four split patterns are (2,2), (3,1), (2,1,1), (1,1,1,1). Before
placing the q universal unit legs, a+c element-bearing rows have odd
residual capacity. Each universal unit can fix at most one, and each
resulting odd row requires at least one odd entry in a split leg.
Consequently the cost is at least s+max(0,(a+c-q)/2)=max(s,a),
using a+2b+3c=3q.

For equality, fill all empty rows by unsplit size-four legs first.
Use universal units on distinct odd residual rows until either the units
or the odd rows are exhausted. If any units remain, there are evenly many
and they can be placed in pairs without creating odd rows. Remaining
capacity is 4s, with each residual row of size at most 3. Break each
row into pieces of 2 and at most one piece of 1. Greedily pair the twos;
if one remains, pair it with two ones; group the rest of the ones by four.
These are the s final legs. Coalescing a two and a one in the same row
gives an entry of 3 and preserves its binary digit count. This realizes
the lower bound, including the case s=0.

If tau is the minimum number of triples covering the ground set, the
old upper coefficient 3 can be replaced by 3/2: choose an assignment
on a minimum cover and note 2a+b=3s and s=tau-q. The coefficient 3/2
is asymptotically sharp: take distinct triples consisting of the same
two common elements and one of the 3q-2 private elements. Every triple
must be used; s=2q-2, and a is at least 3q-4, with equality by sending
the common elements to different rows. The optimum for q>=2 is
3q-4.

Replay: exhaustive residual-capacity DP on all 112 sorted feasible
element-load profiles with at most seven rows, trying every unit placement
and every size-four split, agreed with max(s,a). This is about the
finite wired allocation model, not the moonshine proof itself.
