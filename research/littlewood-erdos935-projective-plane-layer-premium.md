# Largest near-neutral odd support layers and their exact repair premiums

On the [1009–1087 PG(2,3) bank](https://github.com/eliottcassidy2000/math/blob/efcb68b20c6ad553d0cb0922e1d700c6f5cb4ff7/research/littlewood-erdos935-projective-plane-three-exact-grid-repair.md), the five-point layer and the seven-point layer both generate the whole Smith group, as predicted by the [support-layer criterion](https://github.com/eliottcassidy2000/math/blob/1fe2ae02062b760fa3e356a3fd7d072ab9cb4875/research/hardy-erdos935-projective-plane-one-support-layer-smith.md). Their prices for the actual demand are very different.

| allowed support size | minimum premium numerator on the old 12 L grid | number of legal move signatures |
|----------------------|--------------------------------------------|--------------------------------|
| five | 148344501273872308649550 | 403 |
| seven | 129751340483465070 | 559 |

The seven-point minimum equals unrestricted. Five alone costs about 1.1433e+6 times more, despite reaching the same states. The five-point solution uses 13 moves, with the support (1,2,7,9,10) used nine times, plus one each at (0,1,6,8,11), (1,2,4,7,10), (0,1,3,10,12), and (0,1,6,7,11). Both paths have nonnegative line-mass lifts; surplus cannot improve either, as 12 min(y) exceeds the total path price. To replay, add `if (T.length !== supportSize) continue;` after extracting T in the loop over support masks in the linked program. The weights are unchanged and the final positivity test is the same.

## General uniform upper bound on the Smith-path cost

Let the plane have fixed order q≥2, v=q²+q+1, and point primes in [P,(1+δ)P] for a sufficiently small fixed δ>0. Let r be their product. Each original line cost is r(1+O_q(P^(−q−1))) and the inverse incidence formula gives each dual price r/(q+1)+O_q(r P^(−q−1)). Thus every support with t in [q+2,2q+1] has target remainder Σ_T y_i−r at a fixed positive distance, in units of r, from both 0 and r for large P. Its legal remainders are k times s₀=∏_(i∉T)p_i, with k coprime to the t primes in T. Once P>t+1, any t+1 consecutive integers contain one such k, since each of the t primes excludes at most one of those integers. Round up to the first allowed k: the overshoot above the target is at most (t+1)s₀ = O_q(P^(v−t)).

In particular t=2q+1 is coprime to q+1. Differences of t-point support indicators generate all point-coordinate differences by a single swap, exactly the kernel of total sum mod q+1 in the Smith quotient. The t-point moves therefore generate every state. In a finite group a generating family gives directed paths as well, and paths can be chosen of length at most number of states minus one. Hence **all repair states have a path of total reduced cost O_q(P^(q²−q))** using only this layer. This is a group-path bound in cleared demand units before rescaling; for a particular integer cover one must still check nonnegativity of the old line masses after the path, as we did for both exact costs above. It is an upper bound rather than a claim about a matching universal lower bound: individual rounding errors may happen to be tiny.
