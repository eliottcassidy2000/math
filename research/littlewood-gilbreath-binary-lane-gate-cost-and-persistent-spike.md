# Gate cost bounds high odd entries, but a short zero run need not cool them

Let E(t),O(t) be the binary and integer lanes after t double difference steps, as in the [exact decimation law](./littlewood-gilbreath-depth122-binary-lane-exact-xor-and-gated-odd-lane.md). The binary lane obeys one-sided XOR. The integer update at (t+1,i) has parents (t,i),(t,i+1), and gate E_(i+1)(t); it is their absolute difference except at a 1 gate with parents 0,h≥2, where it is h−2.

## An all-level path bound

Give a backward edge into either parent the cost of its gate, 0 or 1. Let C(T,i) be the minimum total gate cost over paths from (T,i) to time zero. If M is the largest initial odd height in that cone, then

    O_i(T) ≤ max(1, M−C(T,i)).

Proof: when the terminal is at least 2, follow a larger parent at every step backwards. That parent is at least the child, hence all heights along the chosen path are at least 2. At a 1 gate the loss along this step is at least one: either the smaller parent is positive and the difference subtracts at least one, or it is zero and the gate subtracts two. Thus the initial height exceeds the terminal by at least the chosen path cost, which is at least the minimum. The [zero-run criterion for exact maximum survival](./gilbreath-binary-lane-maximum-survival-zero-run.md) is the zero-cost case; positive costs can be computed by the single recursion C(t+1,i)=E_(i+1)(t)+min(C(t,i),C(t,i+1)), with C(0,i)=0. This is an upper bound, not a claim that minimal-cost paths always attain the bound.

## Every cooling schedule is realizable on the left spike, and no-zero-run is insufficient

Set O(0)=(M,0,0,…). At each double step the support stays at the left endpoint. While the height is at least 2 it decreases by exactly 2·E_1(t), and after it falls to 0 or 1 it stops changing. Thus for any t≥0,

    O_0(t)=max(M mod 2, M−2Σ_(r<t) E_1(r)).

The gate schedule is completely programmable: E_1(r)=XOR_j (binom(r,j) mod 2) E_(1+j)(0). This is a unit triangular transform over F2, so any finite or infinite prescribed gate sequence uniquely determines the corresponding initial binary tail. This is a synthetic boundary model, not a claim that prime half-gaps realize those lanes.

In particular E(0)=(1,1,1,…) has **no zero run at all**, yet E(t) is identically zero for every t≥1. For M≥4 the original odd spike loses just two and stays at M−2 forever. Even apices are always cool in this example; all sufficiently late odd apices are hot. So excluding long zero runs on one initial binary lane controls its exact top height, but cannot by itself prove cooling to 0/1. A sufficient persistence-based hypothesis must control cumulative Pascal gate visits, not just the initial run lengths.
