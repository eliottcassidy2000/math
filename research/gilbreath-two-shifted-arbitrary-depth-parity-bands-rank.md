# Two shifted Gilbreath parity bands: exact rank at arbitrary depths

The [dyadic two-lag interval law](https://github.com/eliottcassidy2000/math/blob/352f1bf69e50ccab7b1fc1aa98d0f0c13145135e/research/ramanujan-gilbreath-two-dyadic-bands-exact-overlap-rank.md) and the [common-start Pascal law](https://github.com/eliottcassidy2000/math/blob/c4829749346cfdd490bea44767eda30fc3ce0635/research/gilbreath-common-start-arbitrary-depth-parity-pascal-rank.md) combine into an exact two-band formula with **different starts and arbitrary depths**.

Band i has start s_i, depth a_i−1 (thus a_i≥1), and width L_i. Translate both starts to be nonnegative. Define
```
s* = max(s₁,s₂),    a* = max(a₁,a₂),
T = min(s₁+a₁+L₁−1, s₂+a₂+L₂−1),
K = max(0,T−s*−a*+1).
```
The joint rank is **L₁+L₂−K**. For two constant parity words of bits ε₁,ε₂ the exact compatibility is:

* K=0: no restriction.
* K>0 and a₁=a₂: the two bits must agree.
* K>0 and a₁≠a₂: the deeper band's bit must be even, with no restriction on the shallower bit.

Every compatible pair of full parity words (not only constant ones) has probability 2^(−L₁−L₂+K) under the fair-site-bit model. Here as before no randomness claim is made about prime residues.

## Proof: two coprime divisibilities and one degree ceiling

Over F₂, represent the fixed site-index shift by X and put Y=1+X. The observation space of band i is
```
V_i = X^s_i Y^a_i · {q(X): degree q<L_i}.
```
The degree ceiling is s_i+a_i+L_i−1. The two factors X and Y are coprime; a polynomial belongs to both spaces iff it is divisible by X^s*Y^a* and has degree ≤T. Thus the shared space has the explicit basis X^(s*+j)Y^a* for 0≤j<K, proving rank and giving all K comparison equations for arbitrary words: expand each such polynomial back in each band's original basis and compare the two reads. This is also the exact number of independent dependencies.

For a constant parity word the band linear functional evaluates X^s_iY^a_i q(X) to ε_i q(1), since coefficient sum is evaluation at 1. On a common observation X^s*Y^a*Q(X), its value is zero when a*>a_i, and is ε_i Q(1) otherwise. Agreement on the whole shared space gives exactly the three cases above, since Q=1 is present if K>0. Thus the odd-run exclusion applies even for arbitrarily shifted, non-dyadic prime bands.

For more than two shifted bands it is unsafe to use pairwise intersections or inclusion–exclusion alone: the one-cell rows Y^a, XY^a and Y^(a+1) are pairwise independent but sum to zero. This is the smallest missing joint relation and explains why the common-start hypothesis in the multirow monomial formula was doing real work. The claim is about parity, not binary heights or the Gilbreath conjecture.