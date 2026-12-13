# Exact loss at every suboptimal swap radius for two-end Lucas bands

Start with the [sharp radius-a theorem](https://github.com/eliottcassidy2000/math/commit/8f1fd877f51f6b8030ceaff645889413f23566b9), [radius-(a-1) boundary](https://github.com/eliottcassidy2000/abstract-structures/commit/91d74d1ab88fe599beb9ed287e56af41d32ec3b7), and [Hall deficit atlas](https://github.com/eliottcassidy2000/abstract-structures/commit/d1e4539c85bf55fd39305e7b1fa98443866e825a).

**Theorem.** Fix a>=2 and 1<=r<a. Take n=a+2^k sufficiently large, with two length-a end blocks and weight w nearest 2^(-1/a)n. The best radius-r fair rejection pairing matches **every nonisolated cold word**. A cold word is isolated iff each end block has fewer than a-r ones. Consequently the exact loss in accepted words versus unrestricted pairing is twice the number
```
sum_(0<=i,j<a-r) binom(a,i) binom(a,j) binom(n-2a,w-i-j).
```
This prices the entire radius staircase, not just its final step.

## The occupancy graph is an interval Hall test

The earlier near-balance calculation makes cold the minority. Use the same block-symmetry transportation lift: an aggregate feasible flow spreads to a fractional word matching by biregularity, then bipartite matching integrality suffices. For cold partial end occupancies i>=j and hot incomplete end occupancy t<a, the shortest choice fills the larger end. The radius-r destination set of a nonisolated partial word is the interval
```
[max(0,j-r), min(a-1,i+j-(a-r))].
```
This follows by counting the surplus ones to move when the full end is increased by a-i and the other end is adjusted by t-j. Filling the smaller end cannot improve this. The interval is nonempty iff i>=a-r. The cold class with both ends full can reach exactly [a-r,a-1]. For transportation it suffices to check every contiguous set of hot levels: a cold interval wholly in a disconnected set lies wholly in one of its contiguous components, so their inequalities add.

## Every relevant cut is strict in the limiting shell

Put p=2^(-1/a), and P_s=Pr(Bin(a,p)=s). The end occupancies converge to independent binomials. In particular P_a=1/2, and the hot marginal at incomplete level t is P_t. We show each nonempty contiguous interval has strict capacity surplus over the cold classes whose allowed set is wholly inside it.

If an interval does not contain [a-r,a-1], it does not contain the destinations of the both-full class. Charge each eligible partial class to its smaller end occupancy j; this belongs to its own allowed interval because i>=a-r. The mass at each j is at most
`P_j^2+2P_j Σ_(j<i<a) P_i < P_j`.
Summing over the interval pays strictly less than its hot capacity.

Any interval containing the full-class destination interval is of the form [l,a-1], l<=a-r. For l=0 the removed isolated class gives strict surplus. For l>=1, partial cold classes contained in this interval must have both ends at least l+r, while the full class contributes 1/4. Let B(l)=Σ_(l<=s<a) P_s. The demand is therefore at most 1/4+B(l+r)^2. To see this is strictly less than B(l), it suffices that
`P_l > Pr(Bin(a,p)<=l)^2`:
using P_a=1/2, this last inequality is exactly B(l)>1/4+B(l+1)^2.

For l=a-1, P_l = a(2^(1/a)−1)/2 >= log(2)/2 >1/4. For l<=a-2, the successive backward ratios up to l are at most 1/3 because q/p = 2^(1/a)−1 <=1/a. Thus Pr(X<=l)<=3P_l/2. Also P_(l+1)>=2P_l and both terms lie below level a, so P_l<=1/6. Consequently (3P_l/2)^2<P_l. This completes all limiting Hall cuts.

There are finitely many level intervals at fixed a. Strict inequalities persist for sufficiently wide exact finite layers. Matching saturates all nonisolated cold words, and one matching pair accepts two words, completing the stated loss formula. This result neither handles arbitrary finite widths nor asserts that any prime cone reaches the model.
