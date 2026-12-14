# All random adjacent-driver mergers share one range clock

The [single midpoint path](https://github.com/eliottcassidy2000/math/commit/ebdf5de61e9a119e14ee3d3337b05e2db376ea3d) makes the worst fair-random adjacent-driver merger time \(C(C-1)\). Keeping the common driver sequence, rather than independently resampling each midpoint, gives an exact formula for the **simultaneous** reset of any entrance interval in \([0,C]\).

Take drivers \(C-1,C\), \(C\ge2\), and write \(B=2C-1\). A midpoint \(c\in\{1,\ldots,C-1\}\) represents adjacent same-parity heights \(c-1,c+1\), absorbed when its fold midpoint becomes zero. Lift it to \(z=2c\in(0,B)\). From the common drivers form a walk \(S_0=0\): on odd steps increment by \(+1\) for driver \(C-1\), \(-1\) for \(C\), and reverse these two increments on even steps. For **every fixed driver word**, and all midpoint entrances simultaneously, their survival is exactly
\[
              -\min_{0\le u\le t}S_u<z<B-\max_{0\le u\le t}S_u .
\]
Thus only the running minimum and maximum of this one walk are needed to track the entire set of unmerged adjacent pairs.

**Why the lift works.** Use the billiard path from the cited single-midpoint proof, numbering positions \(0,\dots,C-1\) in the order \(0,C-1,1,C-2,2,\dots\). Its old position is \(\min(2c,B-2c)\). Unfold the path to the interval \([0,B]\) by projecting \(u\) to \(\min(u,B-u)\). The central edge folds to the holding loop at the far endpoint of the billiard path. On an even unfolded position moving right uses driver \(C-1\) (equivalently, a path edge of odd index), and on an odd position moving right uses driver \(C\); this rule holds on both sides because \(B\) is odd. All entrances \(2c\) are even. Therefore the same increment applies to every unfolded particle until it hits 0 or \(B\), which both project to the absorbing midpoint zero. This proves the two-record test without independence. A direct check compared 135,168 live/dead states for every eight-fold word at \(2\le C\le12\).

## Exact mean, and even exact tail by interval walks

For fair iid letters the walk \(S\) is simple symmetric. Let \(0<z_1<\cdots<z_m<B\) be the lifted midpoint entrances of the interval to reset (or any specified collection of adjacent pairs). Its reset time \(T\) is the largest of their first exit times. At each time the survivors are a consecutive run of indices. Its nonemptiness indicator equals the number of surviving indices minus the number of consecutive pairs that both survive. No higher-order correction is needed.

For the one-coordinate term, survival means the common walk stays in \((-z_i,B-z_i)\). For the two-coordinate term with \(z_i,z_{i+1}\), it stays in the narrower interval \((-z_i,B-z_{i+1})\). Integrating the identity in discrete time and using the elementary gambler's ruin mean (distance to left times distance to right for a symmetric walk) gives
\[
\begin{aligned}
 \mathbb ET
 &= \sum_{i=1}^m z_i(B-z_i)-\sum_{i=1}^{m-1} z_i(B-z_{i+1})\\
 &= z_m(B-z_m)+\sum_{i=1}^{m-1} z_i(z_{i+1}-z_i).
\end{aligned}
\]
The same difference of survivor probabilities gives the **whole exact tail** at any finite time via ordinary killed interval walks. This is not a union bound and does not assume the midpoint clocks are independent.

For \(I_d=\{p,p+2,\ldots,d\}\subseteq[0,C]\), \(p=d\bmod2\), put \(m=(d-p)/2\). If \(m>0\) the mean is
\[
        (2d-2)(B-2d+2)+8(m-1)(m+p-1).
\]
For \(m=0\) the interval is already reset. At \(C=10\) this gives **146** folds from the whole even rail and **144** from the whole odd rail, against the worst single midpoint mean **90**. On either full parity rail the leading mean is \(2C^2+O(C)\), asymptotically twice the worst single midpoint mean. In fact the survivor interval's length is \(B\) minus the range of the common walk; on a full parity rail the last midpoint disappears when that range is within four of \(B\), deterministically. Compare the usual range stopping time for this scaling interpretation. This is a common-driver toy model, not a premise about prime-gap randomness.
