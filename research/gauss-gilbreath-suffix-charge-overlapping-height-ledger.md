# The suffix-charge ledger needs no self-height restart

Extend [Littlewood's overlapping cap schedule](./littlewood-gilbreath-2450-terminal-gaps-32-layers.md) and [state-free Pascal restart](./littlewood-gilbreath-pascal-charging-window-state-free-restart.md). The existing protocol waits for a column to reach the previous cap before starting its next charge window. An exact max-plus inequality eliminates this dependency, using **one suffix charge per predecessor cap**. It never reads appended parity.

Let x(t) be a column, y(t) its left predecessor, q(t)=y(t) mod 2, and H(t) any deterministic upper bound for y(t). Start with x(t0)<=B. If x(t) has a bound X(t), then the absolute-difference update has the bound
```
X(t+1) <= max(H(t), X(t)-q(t)).
```
Indeed if x<y it stays below H; if x>=y it drops by y>=q. Iterating for this fixed parity word and putting Q(a,t)=sum_(a<=i<t) q(i) gives
```
x(t) <= max(B-Q(t0,t), max_(t0<=r<t) [H(r)-Q(r+1,t)]).
```

Take a cap grid h_0=B>h_1>...>h_L, and let T_i be the time from which the predecessor is certified permanently <=h_i. We may replace T_i by max(T_i,t0), take T_0=t0, and allow a missing certification time of infinity. For each target h_l, sufficient conditions at the current column are, for all i=0,...,l−1,
```
t >= T_(i+1) and  min_parity Q(T_(i+1),t) >= h_i-h_l.
```
Once reached, the target height stays permanent because the predecessor is already at most h_l. To see why these are sufficient, the last possible time with H(r)=h_i is T_(i+1)−1. The corresponding suffix is shortest and therefore makes the worst subtraction. The initial B-term is also dominated by the i=0 suffix. Thus the new completion time is the maximum of ordinary Pascal charge deadlines, one for each predecessor seam, and requires no previously certified height of the **current** column. The parity minimization is still legitimate even if different suffixes minimize at incompatible words.

## It dominates the previous equal- or unequal-layer schedule

In the old schedule, by the time the current column finishes layer l, each of its charging windows for layers i+1 through l lies after T_(i+1), and the windows are disjoint. Their quotas sum to h_i−h_l. So the wider single suffix satisfies every new condition by superadditivity, for every permitted parity word. This proves dominance for every site and layer on the same input. It does not assert a strict numerical gain on the actual anchored prime tape.

The local inequality can be strict. At distance 1 take a parity family consisting of a baseline 001110 and its complement, which is a legitimate restart coset (its source is 01001). If the predecessor is already binary, use cap drops 3→2→1 starting at tick 0. The sequential independent windows certify one charge after three ticks and another after the next three. The one suffix of length four has prefix 0011, hence already certifies two charges, so the new ledger finishes at tick four, not tick six.

The operation is the arithmetic version of keeping a shared mark until both cuts are paid: two separate minimizations allow different adversarial complements, while the single suffix preserves the one physical parity word. The finite anchored width still requires an exact replay; no infinite Gilbreath statement follows.
