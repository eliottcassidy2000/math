# Cost-one two-chamber relay still has no field section

Let p≥5. Take two zero-cost matrix chambers in a relay network, one of them, A, of height h_A≥2 and size m_A≥2. Suppose the two opposite shortest costs sum to one (both directions are active). The reduction of the full relay group to its field quotient does **not** split. This closes the two-chamber case of the [cost-one question](https://github.com/eliottcassidy2000/math/blob/77777c901fad1b0852dc75434665cf6e17cb0f00/research/littlewood-relay-reductive-shadow-lifting-obstruction.md). The unrestricted case with several chambers is not covered.

Let g be any lift of the field element which is one elementary transvection in A and identity in the other chamber B. Use integral representatives in the block chart of the [full relay group](https://github.com/eliottcassidy2000/math/blob/fe1e4a1e0f1f01e68ba6195f74f2eeea21322637/research/riemann-relay-zero-cost-block-ldu-and-integral-order.md). Write its A-block as U+pE, U=I+N where N is a matrix unit and N²=0, and its B-block as I+pF (if h_B=1 choose F=0). Call the intervening blocks X,Y; their valuations sum to at least one. Reduction at unequal heights is compatible with the ascent cost, so we may calculate the final A-block modulo p² by ordinary block matrix products of lifts.

In the A-block of g^p, a term containing two complete excursions into B is divisible by p². A single complete excursion can ignore all the diagonal corrections pE,pF, since the excursion already costs one. The no-excursion term is
```
(U+pE)^p = U^p + p Σ_(r=0)^(p−1) U^r E U^(p−1−r) mod p².
```
The summed coefficients are polynomials in r of degree at most two, so every sum vanishes mod p at p≥5. It leaves U^p=I+pN.

For the one-excursion terms let r and s be the numbers of A-steps before and after the two intervening edges. There is exactly one number of B-steps for each r,s≥0 with r+s≤p−2, and the contribution is
```
Σ_(r+s≤p−2) (I+rN) XY (I+sN).
```
The four coefficients of XY,NXY,XYN,NXYN are respectively binom(p,2), binom(p,3), binom(p,3), and binom(p,4). For instance the last is the coefficient of t^(p−2) in t²/(1−t)^5, obtained by multiplying the generating functions for r, s, and the number of remaining B-steps. All four are divisible by p. Since XY is already divisible by p, the one-excursion contribution vanishes mod p² even at p=5. Therefore the A-block of g^p is I+pN, not identity. Every lift has order larger than p; a section would have to lift the order-p field element to an order-p element, contradiction.

The argument uses exactly two chambers. With more chambers a single low-cost excursion can include additional edges without spending another p-adic digit, and the four binomial coefficients above no longer count all its contributions.
