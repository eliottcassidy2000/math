# Every fixed odd-part Mondrian ray has one of two logarithmic costs

Fix an odd positive integer c and put N=c·2^k. Let d_N be the least exponent of 2 in the clearing side of a perfect square in the two-24-panel full-cut grammar. Then, as k grows with c fixed,

```
d_N = N/5 + β(c) k + O_c(log k),
β(c) = 3/10 if 5 does not divide c; 1 if 5 divides c.
```

This extends both the [pure power-of-two calculation](https://github.com/eliottcassidy2000/math/blob/01842b45a87fd13e1cff6d8ebfd288aeeb31d836/research/mondrian-two-panel-power-of-two-logarithmic-rise.md) and the [5-times-power-of-two envelope](https://github.com/eliottcassidy2000/math/blob/bb8da9363dc4bbb3de57411481581e44fd9c2fc5/research/mondrian-two-panel-sharp-positive-logarithmic-envelope.md). The classification is for rays of fixed odd part; it need not apply when c varies with k.

## Nonterminating binary prefix: 5 does not divide c

By the uniform upper bound, it suffices to study d≤N/5+O_c(k). The signed three-spine ledger gives inner counts a,b within O_c(k) of 2N/5: each inner width spread is at most 2d−k and the outer swing is at most d. Put x=floor((a−1)/2), y=floor((b−1)/2), z=floor((a+b)/2) and F=N/2. The residues of c/5 and 2c/5 have base-two period four, each period containing two ones. Thus each of x,y,z has digit sum k/2+O_c(log k): changing the bottom O_c(log k) digits can propagate through at most a bounded number of periodic bits above that cutoff. In particular s₂(x)+s₂(y)−s₂(z)=k/2+O_c(log k).

The negative outer run ends at F, with s₂(F)=s₂(c)=O_c(1). The positive run ends at F−1, with s₂(F−1)=k−1+s₂(c−1); the positive valuation endpoint is d−k, so this larger digit sum costs no additional net budget. In either sign the outer budget plus its endpoint digit sum is at most d+O_c(1). Together with the two inner spreads, the ledger gives N≤5d−3k/2+O_c(log k).

For the upper bound take even a within 1 of 2N/5+k/10, and use the [consecutive-arm construction](https://github.com/eliottcassidy2000/math/blob/97339aaabf67098f20921d6e4f81e692747d1a52/research/mondrian-two-panel-one-fifth-logarithmic-error-one-late-prime.md). It remains valid with this O(k) adjustment: a escapes the four fixed forbidden sizes and the same late-prime interval still fits. Its two exact dyadic costs are N−2a+s₂(a)−s₂(F) and 3a−N−19−2s₂(a)+s₂(F)+k. Here s₂(a)=k/2+O_c(log k), so both costs are N/5+3k/10+O_c(log k).

## Terminating binary prefix: 5 divides c

Write c=5b with b odd and Q=b·2^k. The same consecutive-arm construction at a=2Q has costs Q+O_c(1) and Q+k+O_c(1). A near-minimizer has inner counts within O_c(k) of 2Q; write m=a+b_{m arm}=4Q+r for the join size (the subscript distinguishes the second arm from the fixed odd multiplier).

If r<0, then z=floor(m/2) is just below 2Q and s₂(z)=k+1−O_c(log k). The anchored outer ledger gives d≥N−m+s₂(z)−O_c(1)≥Q+k−O_c(log k). If r≥0, take an arm n=2Q+δ with δ>0. Equal arms at 2Q cannot occur in a near-minimizer: equal starting signs repeat strip widths, and opposite signs force two Q-scale budgets of size about 2Q each into one interval of length about 2Q.

On the high arm, a native width records the full inner signed shift ±n+O_c(log k); a terminal strip has inner valuation O_c(log k). Both get the same junction shift and outer shift. A vertical junction contributes O_c(log k) when r>0 and −k+O_c(log k) when r=0; a horizontal junction contributes zero. The absolute outer shifts are as follows:

| Outer direction | r>0 | r=0 |
|---|---:|---:|
| Negative | Q−r+O_c(log k) | Q+O_c(1) |
| Positive | Q−r−k+O_c(log k) | Q+O_c(1) |

These follow by taking differences of 2u−s₂(u) at the first and last halved even indices. In particular s₂(2Q−1)=k+s₂(2b−1), while s₂(F−1)=k−1+s₂(c−1); the two long tails cancel in the exactly aligned positive run. As in the 5·2^k proof, the native shift must oppose the outer shift. At r>0 the native width already forces the charge Q+k−O_c(log k). At r=0 and a horizontal junction, either the native width (negative outer run) or the terminal strip (positive outer run) hits the upper endpoint and incurs k. At r=0 and a vertical junction the mark swaps: either the terminal strip (negative outer run) or the native width (positive outer run) hits the lower endpoint at most −Q−k+O_c(log k). Thus d≥Q+k−O_c(log k).

The finite distinction is the orbit of the balancing address under binary multiplication: off zero modulo 5 it has period four and density one half; at zero the orbit is terminating, and a perturbation immediately below the junction exposes an entire block of ones. It is the marked gluing interpretation of the older distinction between a periodic residue and a genuine endpoint carry.
