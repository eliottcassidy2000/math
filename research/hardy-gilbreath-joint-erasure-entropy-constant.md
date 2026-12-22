# Constant term in the optimal joint erasure entropy

Start from the exact [majorizing class law](https://github.com/eliottcassidy2000/math/blob/5e0b0c1764cbe87603d6a37b7ed0ba67f6e67a21/research/lagrange-gilbreath-1440-exact-joint-erasure-prefix-storage.md), independently obtained in the [joint-prefix calculation](https://github.com/eliottcassidy2000/math/blob/bd1544cdd68ffe424b09d3148617e8b1631778d9/research/littlewood-gilbreath-1440-joint-erasure-optimal-prefix-storage.md). This treats the displayed 1440-phase witness, one announced phase erasure per window, and uniform switch words.

Let K~Binomial(m,3/4). The majorizing checksum label I, conditional on K=k, is uniform on {1,...,A_k} where A_k=2^(m-k) 3^k. By the chain rule,
```
H(I) = m(1/4 + (3/4) log₂ 3) + H(K) − H(K|I).
```
It is known from the joint law that the redundancy relative to the clique entropy is (1/2)log₂ m+O(1). The exact constant for **entropy** is
```
H(I) = m(1/4 + (3/4)log₂3) + (1/2)log₂m
     + (1/2)log₂(2πe·3/16) − (3log₂3−2) + o(1).
```
The constant is approximately −1.9153106666 bits.

## The conditional entropy that survives

For label i, write J=min{k:A_k≥i}. Conditional on I=i, the distribution of K depends only on J, because
```
P(K=j+d | I=i) ∝ P(K=j+d)(2/3)^d ,  d≥0.
```
Also P(K−J≥d|K=k) ≤ (2/3)^d: it is exactly A_(k−d)/A_k when d≤k, and zero otherwise. Thus with probability 1−O(m^(−1/3)), J lies within m^(2/3) of 3m/4, by concentration of K and the geometric gap (the constant factor in the window is immaterial). For all such j and fixed d, P(K=j+d)/P(K=j)→1 uniformly. Moreover the ratio between successive binomial probabilities decreases as k grows, and at j is 1+o(1) uniformly in that window. After weighting by (2/3)^d the entire posterior is dominated by a fixed geometric envelope. Its entropy therefore converges uniformly on the typical range to the entropy of a geometric law P(d)=(1/3)(2/3)^d. Off that range its entropy is at most log₂(m+1), whose contribution tends to zero. The geometric entropy is log₂3+2log₂(3/2)=3log₂3−2. Stirling's formula (or a Taylor expansion of the binomial log mass on its central window) gives H(K)=(1/2)log₂(2π e m·3/16)+o(1).

The optimal binary prefix length lies between this entropy and this entropy plus one bit, by the exact majorizer and the usual integer-length coding bound. We have not asserted a limiting constant for the Huffman redundancy itself. This refines the phase-checksum information budget, not the Dickson step or Gilbreath conjecture.
