# Invert the two prime-ending distance bounds without a search

Use the [dyadic driver distance theorem](hadamard-gilbreath-dyadic-driver-exact-prime-ending-distance.md). Suppose two length-L=2^k blocks differ but have a first nonzero driver at m≥1. If the raw gap mismatches are at most A and the ending mismatches (allowing a global swap) at most B, set a=floor(log₂ A), b=floor(log₂ B). Then the most delayed possible m in the binary model is an explicit maximum over just k trailing-zero lengths.

For each z=0,...,min(k−1,b), define
```
r_z = min(k−z−1, a−1, b−z).
m_z = 2^k − 2^(k−r_z) + 2^z .
```
For a≥1 and b≥0, the exact maximum is max_z m_z. If a=0 there is no nonzero m≥1 satisfying the stated raw cap. Inputs A=0 or B=0 admit none in the given nonzero setting.

**Proof.** Write m as a binary word with z trailing zeros. Its lowest one is at z, so c=popcount(m)≥1 and popcount(m−1)=c−1+z. The two sharp lower bounds from the prior theorem are equivalent to c≤a and c−1+z≤b. Fix z. The maximal m uses as many higher ones as allowed and puts them at the most significant r_z positions. This gives the formula, since r_z higher ones contribute 2^k−2^(k−r_z). Finally the same binary example f=(1+X)^m attains both distance lower bounds together, so these constraints are sufficient for the abstract model and the upper bound is optimal.

For L=256, two raw mismatches and at most 127 ending mismatches force m≤64; allowing one more ending mismatch permits m=128. Four raw mismatches and at most 16 ending mismatches give maximum m=136. The jump structure comes from decrementing a binary address: the gap read pays the total ones, the ending read pays those same higher ones plus the trailing-zero depth. These are exact inversion rules for a potential prime-side mismatch bound in the same marked window, not such a prime-side bound. They do not cover a completely silent band f=0, and they do not estimate the subsequent incoming height.
