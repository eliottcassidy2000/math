# Near-quartic returns decode five copies of the named block

Let B=10^D, D≥1. If a real y has 5D+2 clean initial digits (6 or 7) and
    ||(B−1)^4 y|| < 1/(25B),
then the first **5D+1 digits** are periodic with period D. In particular they consist of five copies of the first D-digit block, and one more copy of its first digit. Moreover, if A is that D-digit block read as an integer, then
    |{y}−A/(B−1)| < 1/[25B(B−1)^4].
This makes the small-residual branch into an explicit certificate for the ordinary prefix, not merely a relation among modular coordinates.

By the [finite quartic identity](https://github.com/eliottcassidy2000/math/commit/c4245bbdf1c457901f7d70e3a2fb52f9264c3490), let z={y}, w={By}. Their difference has magnitude less than 1/[25B(B−1)^3]: both tails are in [.6,.8), so their circular separation is their ordinary separation. Suppose their first distinct digit occurs at position i≤4D+1. Both have one more clean digit available. The tails immediately after the differing digit each start with a clean digit, so they lie in [.6,.8). Hence the contribution of those tails is at most .2·10^(−i), giving a separation of at least .8·10^(−i)≥.08/B^4. But 1/[25B(B−1)^3]≤.04(10/9)^3/B^4<.08/B^4. Contradiction. Thus the shifts agree through 4D+1 and the clean prefix has the claimed period.

Since w=Bz−A exactly, (B−1)z−A=w−z, proving the rational approximation with its specified numerator. At all orders one can use the same final decoding whenever a [near-nilpotent branch](https://github.com/eliottcassidy2000/math/commit/604ca775642d501f32f216e34549d60e51240602) gives sufficiently small first difference relative to the number of shared clean digits. This is one way to compare the measured fourth-residue precision against actual decimal repetition.

Archive: [marked decimal lag gaps](https://github.com/eliottcassidy2000/math/commit/b6cfa75a789ef9bd8fcff650f6b5d46451d3f0f7), [Collatz first-hit boundary](https://github.com/eliottcassidy2000/math/commit/ae76c0a53e21730173c5a661e55022b8e3222630), and [guarded Ferrers precision](https://github.com/eliottcassidy2000/math/commit/0fb2bd2f6e9cb448ac26cbb75e16c4df2fbc481f). No claim that pi fulfills the triggering small-residue condition arbitrarily late.
