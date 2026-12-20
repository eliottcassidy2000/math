# Exact controlled reset time and charge for the prime-2 wall recurrence

The [prime-2 recurrence under a right-hand cap](https://github.com/eliottcassidy2000/math/blob/2bfda903bfb26d663697473cc3facc3d1baaf558/research/heraclitus-gilbreath-cap-two-spike-transport-at-prime-two.md) describes the wall by Y=(apex−1)/2 with update
`
f_b(y)=max(y−b,b−y−1),   y,b nonnegative integers.
`
Here the symbol b is a right-hand half-gap apex. In this note the symbols are *controlled* in the range 0≤b≤r, not chosen by prime arithmetic. Starting with all Y in {0,...,H−1}, a reset word must send every possibility to 0, not just make their images coincide at an unknown state.

**Exact optimal time.** For H≥1 and r≥1, let T(H)=max(H−r,ceil(H/2)). The shortest reset length is exactly the number of iterations of T needed to reach 1. In particular unrestricted cost is ceil(log2 H). With a cap, take k=max(0,ceil((H−2r)/r)); the exact time is k+ceil(log2(H−kr)).

Proof. The image of any consecutive interval of L input integers is again an interval, because neighboring values map to values differing by at most one. At most two input values map to any single value, so the image size is at least ceil(L/2). Also, any loss of cardinality comes from pairs on opposite sides of the fold at b−1/2. There are at most b nonnegative integers strictly left of that fold, so the number lost is at most b≤r. The resulting lower bound T(L) is monotone in L. A prefix interval 0 through L−1 attains it by choosing b=min(r,floor(L/2)): its image is exactly the prefix of size L−b. Thus all lower bounds are simultaneously attained from the starting prefix, and the final singleton is 0. While L>2r the greedy step subtracts r; once L≤2r it halves with rounding up, proving the formula.

**Exact optimal charge.** The minimum total symbol weight Σb is H−1, attained by the same time-optimal word. Each step loses at most b candidates, so the lower bound holds even if the reset is allowed arbitrarily many steps. Moreover, weight H−1 is possible only by choosing b≤floor(L/2) at each step on the current prefix: each step must lose exactly b states, and larger b cannot do so on a prefix. Conversely iterating any such choices down to L=1 is optimal in total weight. This distinguishes literal uncertainty reduction from a lucky reset of a single initial state.

For example H=144 and r=8 give 16 initial steps of size 8, then four halving steps, hence 20 steps and total charge 143. These are control budgets on a recurrence, not estimates of how often any specified word occurs at an actual prime start. A finite actual-prime right word can be tested by transporting the two endpoints and the fold minimum of the uncertainty interval; no enumeration of its initial states is needed.
