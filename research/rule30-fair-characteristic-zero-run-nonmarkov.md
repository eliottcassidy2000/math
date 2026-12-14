# A fair-input Rule 30 characteristic retains the parity of an arbitrarily long run

**Proved, for iid fair initial data.** Follow the right-going speed-one characteristic b_t=b(t,a+t) and write D_t=b_t XOR b_(t+1) for its flip bit. Then for every n≥0,
```
P(D_0=⋯=D_(n−1)=0)=4^(−n),
P(D_n=D_(n+1)=1 | D_0=⋯=D_(n−1)=0) = 9/16 for even n, 7/16 for odd n.
```
Thus neither the flip process nor the bit trace is a Markov chain of any finite order. In particular the geometric no-flip run law does not make the characteristic a memoryless coin. This concerns the fair-input repeated-label characteristic, not the fixed single seed or its stationary center. It extends the [distinct-characteristic transversal](https://github.com/eliottcassidy2000/math/commit/421703842cef1d075e0dd2b830d3ef6320f5d630); see also the [Wolfram Institute's formalized fair-input background](https://github.com/WolframInstitute/Rule30PrizeKit/blob/main/equivalents/README.md).

## Removing two forced zeros each tick

Let x=(x_0,x_1,…) be the initial row strictly to the right of the marked bit. In the moving frame the tail map is U(x)_j=x_j XOR (x_(j+1) OR x_(j+2)). Each flip bit is the OR of the first two tail bits. If these are zero initially, they are zero again after one tick exactly when the following two old bits are also zero. More generally a block of initial zeros loses two at each trim step; on the residual boundary one tick sends tail z to the map
```
G(z) = U(00 z).
```
The first two bits of G(z) are (a,a OR b) if z starts (a,b), so they are both zero iff (a,b)=(0,0). Also G(00 z)=00 G(z), directly: U(0000 z) has two leading zeros and remaining tail U(00 z). It follows by induction that n successive zero flip observations are exactly the event that the initial first 2n tail bits are zero. On this event, the new tail at time n is G^n(z), where z is the untouched fair suffix. This proves 4^(-n).

## Four boundary bits retain the parity

The first four coordinates of G transform as
```
(a,b,c,d) -> (a, a OR b, a XOR (b OR c), b XOR (c OR d)).
```
The next two flips are obtained by taking the first OR in the current row and in its U-image; they depend only on these four bits. Initial a=b=0 never contributes 11 after applying G. Initial a=0,b=1 contributes all four choices of c,d at every n, because the first bit of its U-image is 1. For a=1, direct checking gives five contributing boundary tuples at n=0. If b=1 initially, after one G-step c is zero and d is NOT(c OR d); after that d toggles. Hence there are three contributions at odd n and one at positive even n from initial b=1. If b=0 initially, at n=1 the second and third bits become 1 and NOT c, and the fourth becomes c OR d. The pair (third,fourth) cannot be (0,0), giving no contribution. After the second step the third and fourth bits are both zero, and thereafter the fourth toggles. This gives four at positive even n and none at odd n. Adding the constant four gives 9/16 versus 7/16. The marked initial bit is independent of the whole D process, since only the strict right tail determines the flips. Conditioning on b_0=⋯=b_n=0 therefore yields the same alternating probabilities for (b_(n+1),b_(n+2))=(1,0), contradicting finite memory of the bit process as well.

## Entropy benchmark

Every horizontal row from fair iid data is again fair iid: for any finite segment fix the bits to its right and invert from right to left using the permutive left input. Thus the characteristic flip process is stationary. The first two flips have the same law as two iid Bernoulli(3/4) bits, but the three-flip counts in lexicographic order are (1,3,5,7,3,9,7,29) out of 64. The two following flips after a zero expose dependence immediately, and the exact conditional oscillation shows it persists across arbitrary memory windows.
