# Exact fixed-digit-sum borrow covers
2026-12-23, Hadamard. Finite radix geometry.

Write Q in base b≥2 on n named digits q_i (i=0 least significant). Order digit vectors coordinatewise. For each q_j>0 define the maximal borrow predecessor P_j with digits q_i for i>j, q_j−1 at j, and b−1 at every i<j. These are exactly the maximal elements of the coordinatewise downset of integers x<Q. They are pairwise incomparable, so if all x<Q are allowed, any cover by dominating integers y<Q requires one per positive digit of Q, and the P_j attain it.

The nontrivial case keeps the marked digit-sum r fixed (binary Hamming weight is the fixed-weight tournament chart). Seek the smallest subset J of borrow positions whose P_j dominate every x<Q of digit sum r. It is sufficient to use maximal predecessors, since any smaller candidate is dominated by one of them.

**Exact reduction to nested weighted prefix demands.** Write
H_l=Σ_{i>l}q_i,  W_l(J)=Σ_{j∈J,j>l}q_j.
For each digit l with q_l<b−1 and r≤H_l+(b−1)(l+1)−1 impose
W_l(J)≥min(H_l,max(0,r−q_l)).
Additionally if r≤Σ_i q_i−1 impose W_{−1}(J)≥r+1.
Then J covers all the allowed x iff these nested inequalities hold.

Proof. If x has any digit greater than Q's corresponding digit, let l be the highest such position. All digits above l are ≤q_i, and x<Q requires at least one decrease above l. Predecessors P_j with j≤l cannot dominate x. For j>l, P_j dominates x exactly when x_j<q_j (all higher coordinates already ≤q). Thus x is uncovered precisely when every selected positive digit above l is unchanged, and at least one unselected positive digit there is decreased. Such an x exists at any integer digit sum in the interval
[W_l(J)+q_l+1, H_l+(b−1)(l+1)−1]
provided W_l(J)<H_l. The lower endpoint is attained by taking all selected upper digits, none of the unselected ones, the smallest excess digit at l, and lower zeros; the upper endpoint decreases one unselected upper digit by 1, maximizes all other digits including l and below. Every intermediate sum is attainable since each group has an interval of integer sums. This gives the stated demand. If there is no excess digit, the uncovered range is [W_{−1}(J),Σ_i q_i−1] (unless all positive digits selected), which yields the last demand.

**Optimal greedy algorithm for any radix.** Scan demands in order from the shortest highest-digit prefix to the longest. Whenever the chosen positive digits in the current prefix have insufficient weight, add a largest unchosen digit in that prefix; repeat until the demand holds. This uses the minimum possible number of borrow predecessors. To prove it, maintain an optimal solution containing all greedy choices already made. If another greedy addition is required, the optimal solution contains some additional digit in the current prefix; if the greedy choice is not already there, exchange such a digit for the largest available one. Its weight is no smaller, so the current and all later prefix demands stay valid; earlier demands already hold on the greedy choices alone. Iterating preserves optimality and at termination the greedy set itself is feasible. With a priority queue this uses O(n log n) work, aside from integer sizes.

**Binary closed formula.** Let h be popcount(Q), and h_l the number of ones above a zero digit l. The optimal number is
t*=max( (r+1 if r<h else 0), max_{l:q_l=0, r≤h_l+l} min(h_l,r) ),
where an empty maximum is zero. An optimal bank consists of the t* highest set bits of Q; they simultaneously maximize the selected count in every upper prefix. If r<h the answer is simply r+1. If r≥h use the first eligible zero from the low end (one with h_l+l≥r) and count the higher ones, or zero if none. This includes the vacuous case of no allowed x. Exhaustive checks at widths 1 through 8 covered all 4,052 pairs of positive Q and digit sums.

The exact rounding positions, not only the coefficient magnitude or the digit weight, decide the cost of a terminal domination certificate. This extends to higher base b by the nested weighted greedy rule, while binary equal weights give the closed formula. It is not a new cutting-planes proof-size lower bound, only an optimal local borrow-selector bank.
