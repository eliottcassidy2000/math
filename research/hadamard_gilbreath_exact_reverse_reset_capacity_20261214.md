# Read the exact reset capacity of a fixed Gilbreath driver word backwards

The [bounded-driver theorem](https://github.com/eliottcassidy2000/abstract-structures/commit/181f29a54ab1df0224104da552a71dcbd6a7f364) prices designed words and gives a necessary charge test for a physical word. A fixed physical word admits an exact, linear-time reverse read: compute the largest entrance interval it can erase, without scanning possible deficits or branching over any inverse paths.

Let F_e(h)=|h−e|, and fix an initial parity p∈{0,1}. For drivers e_0,…,e_(r−1), first compute the marked orbit z_0=p, z_(i+1)=F_(e_i)(z_i). At the end set J_r={z_r}. For i=r−1 down to 0, if J_(i+1)=[a,b] on its parity rail, form the two intervals
    [e_i−b,e_i−a],    [e_i+a,e_i+b].
Intersect with the nonnegative rail of parity z_i. Merge the two if they overlap or the endpoint gap is exactly two. Keep only the resulting component containing z_i, calling it J_i.

**Exactness.** An adjacent pair of inputs on one rail has folded outputs equal or adjacent on the next rail. Thus the image of a connected rail interval is connected. At stage i, the whole set of heights giving terminal value z_r may have many components, but the component containing z_i must map into the unique terminal-value component at stage i+1 that contains z_(i+1). Inverting that one component and taking the component at z_i therefore gives precisely the desired interval; no discarded inverse branch could join it. Induct backwards from the singleton end condition.

In particular J_0 starts at p, and its upper endpoint is the exact maximum d of parity p for which the suffix resets {p,p+2,…,d}. Every larger d of the same parity fails, regardless of the total charge. Two runs compute both capacities in O(r) fold/interval operations. The word (3,2) erases even entrance deficits through 6, whereas the reverse word (2,3) erases only deficit 0; their length and available charge are identical. This is an exact physical-suffix test, not a claim that an actual prime gap supplies any desired word.

The replay checks 74,898 parity/word cases (all drivers in 0,…,7, length at most 5) by comparison with direct enumeration of the first failing height.
