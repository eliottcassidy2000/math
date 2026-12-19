# Rule 90: every finite spatial pattern appears early or never

Let a finite Rule 90 seed have diameter D, and let k be the length of an observed window (with any binary pattern, including a specified zero mask). Choose a power of two B>D and B≥k. Every k-bit spatial window that ever occurs anywhere in the Rule 90 orbit already occurs by row **2B−1**. Thus any deterministic local rule of radius R that otherwise tracks Rule 90 on the same seed either agrees forever or first disagrees by row 2B, for B>D and B≥2R+1. This generalizes the [Rule 218 triple test](https://github.com/eliottcassidy2000/math/blob/97baffbffa1d10dda0211bddccb4b7ae39a15e88/research/rule218-exact-finite-state-test-arbitrary-seed.md) from 111 to arbitrary windows and to finite-radius comparisons. The assertion concerns a window located anywhere, not time patterns at a prescribed stationary site.

## Proof

Translate the first occupied seed site to 0 and write the seed polynomial P, degree D. Up to shifting each row, the time-t polynomial is P(X)(1+X²)^t. Write t=aB+b with 0≤b<B, so it is the product of low polynomial Q=P(X)(1+X²)^b (degree <3B) and high polynomial (1+X^(2B))^a.

For a window starting at qB+r, 0≤r<B, its B-block indices are q or q+1, since k≤B. A specified low coefficient can come from low block 0,1 or 2. Therefore the entire window depends on high block coefficients only at the four consecutive addresses q−2,q−1,q,q+1. The two odd high addresses vanish. At the other two addresses the coefficients form an adjacent pair in the binary Pascal row of index a (zero outside that row). The only four possibilities are 00,01,10,11.

All four pairs are realized using a'=0 or 1: the singleton Pascal row provides the first three by translation, and the row 11 provides the last. Choose a new q' of the same parity as q so the two even high addresses are the desired adjacent pair positions, and retain r and b. The low polynomial and its projection against the pair are unchanged. The new time a'B+b is at most 2B−1. This marks the shift as well as the digit, so a pair can be moved even when the window crosses a block boundary. Comparing a second local rule simply asks whether any neighborhood on which its table differs appears in the Rule 90 orbit; a first such occurrence causes the first difference one step later.

This is a parity/Pascal control for the user’s automata and Gilbreath comparison. It does not extend to the integer absolute-difference dynamics, nor to a Rule 30 column held fixed in space.


## Rule 150: all finite seeds and all spatial windows by row 4B−1

Replace the high polynomial by (1+X^B+X^(2B))^a. The same support argument yields four consecutive high coefficients, now with no forced zero parity. For the single-seed polynomial (1+X+X²)^a there are exactly 14 four-bit words: all except 1001 and 1111. At even a the row is supported on one parity, excluding both. At odd a, if c is the lower row, each odd site is c_j and the even site between c_{j−1} and c_j is c_{j−1} XOR c_j. For either word the supposed two neighboring odd readings contradict this XOR. The other 14 occur already in rows 0,1,2,3, including windows extending into the zero exterior: these rows have polynomials 1, 1+X+X², 1+X²+X⁴, and 1+X+X³+X⁵+X⁶. Thus a'=0,1,2,3 and a new high address reproduce the four-bit pattern, giving the bound 4B−1.

This spatial theorem is different from the [stationary temporal Rule 150 horizon](https://github.com/eliottcassidy2000/abstract-structures/blob/14e427d9cf842fb598baf9584f15da2234181d89/abstract-concepts/gauss-rule150-common-window-linear-replay-horizon.md): there the cut is at one fixed spatial site and the interval runs in time.
