# Exact synchronization capacities for an uncertain anchored Gilbreath wall

**Proved for a controlled fold schedule, not for prime-supplied creases.** The [actual-prime parity supply and wall debit](https://github.com/eliottcassidy2000/math/blob/509ab0083edc8f57d0c60ca3deb863fb8d495113/research/littlewood-gilbreath-left-pascal-support-and-exact-wall-debit.md) tracks a single known wall. Here start from every possible wall in an odd interval and ask which finite input budget is enough to send them **all** to 1. The [Ferrers full-capacity condition](https://github.com/eliottcassidy2000/math/blob/a0b0c6db968a57b24de9f753bf3cf7372128905a/research/hadamard-gilbreath-fold-saturation-signed-exponent-box.md) allows freely placed creases for general target packets; the present problem has a contiguous anchored packet and specified height caps.

Set y=(w−1)/2. At a nonzero bulk half-height h the wall updates by T_h(y)=max(y−h,h−y−1), the integer half-offset fold. A zero bulk height does nothing. Starting from every y in [0,R], the least possible remaining diameter after one active update constrained by 1≤h≤H is
```
f_H(R) = max(floor(R/2), R−H).
```
It is achieved by h=min(H,ceil(R/2)) when R≥1; if R=0 use h=1. The image under this choice is again anchored at zero.

For necessity even if earlier choices moved the interval, write the current possible values as [a,a+D] in the nonnegative integers. Each image remains an integer interval because adjacent images differ by at most one. At most two inputs map to a single output, so any resulting diameter is at least floor(D/2). If the crease is outside, diameter is unchanged; if inside, the image contains 0 and its maximum is at least a+D−h≥D−H. These give the lower bound for every schedule. For sufficiency on [0,R], the chosen h gives lower endpoint 0 and upper endpoint max(h−1,R−h), equal to the displayed optimum. Monotonicity in R lets the same argument iterate, so greedy anchoring loses nothing.

## Exact capacity and ordering

If a suffix of updates can synchronize all 0≤y≤b, adding a preceding update with cap H extends that capacity to
```
g_H(b) = min(2b+1,b+H).
```
Work backward from b=0 to get the sharp capacity for any ordered list of caps. For k identical caps H, set m=min(k,1+floor(log₂ H)). The largest synchronizable initial excess is
```
B_k = 2^m−1 + H(k−m).
```
For instance four updates with H=3 synchronize every odd wall up to 19; wall range 1 through 21 cannot be guaranteed by four such updates. If the caps may be reordered, put larger caps **earlier**. To prove it, let A≤B and write g_H(x)=x+q_H(x), q_H(x)=min(x+1,H). Then g_B(g_A(x))≥g_A(g_B(x)). If A≤x+1, q_A is already constant and this is just monotonicity of q_B. Otherwise both increments at x equal x+1, and q_B increases at least as much as q_A thereafter. The larger cap is applied later in the backward recursion and therefore earlier in physical time.

This separates three exact issues: [near-halving](https://github.com/eliottcassidy2000/math/blob/4d6732faa208325c9d09459cc03c468bdffd91f9/research/gilbreath-near-halving-crease-defect-and-marked-origin.md) controls diameter without guaranteeing the origin; [the marked triangle wave](https://github.com/eliottcassidy2000/math/blob/2c16cc0025876ced82474cf322a7d856731cbe1f/research/nemenyi-gilbreath-triangle-wave-fold-depth-all-heights-lengths.md) asks to retain different specified output heights; and [the single-wall active-clock bound](https://github.com/eliottcassidy2000/math/blob/64060070b7f110b083454ac3fb2ae6453af1ebf1/research/hadamard-gilbreath-sharp-active-clock-wall-budget.md) prices actual supplied hot inputs rather than optimizing a synchronizing choice. Here a single chosen sequence erases a whole anchored range of initial heights. Verified the minimum and attainment by exhaustive reachable integer intervals for 1≤H≤8, 0≤R≤40, and up to six folds (1,968 cases). None of the controlled schedules is asserted to be supplied by actual consecutive primes, and a later hot input can still re-open a recovered wall.
