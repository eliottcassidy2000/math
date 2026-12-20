# Arbitrary linear two-lie banks: an unconditional 21–22 bracket in the stronger support model

The [moment rigidity result](./gilbreath-row172-joint-22-moment-exact-compression-rigidity.md) rules out fewer than 22 extra bits only for linear functions of those two fixed moments. Without that moment restriction one still gets a 21-bit lower bound. This does not assume any extra actual Gilbreath false tapes.

Restrict the original coordinates to the 1526 small primes, but retain one distinguished large-prime coordinate so that a used small support of size one may be padded. Even without the large coordinate, the natural stronger model that demands correction of *all* small-prime supports of weights 1–4 gives a systematic binary linear code of minimum distance at least five: encode x as (x,Lx). Supports of weight at least five already have systematic distance at least five. Disjoint radius-two Hamming balls imply
```
2^r ≥ 1 + (1526+r) + binom(1526+r,2).
```
For r=20, the right side is 1,195,832, above 2^20=1,048,576. Smaller r are also impossible, since a smaller systematic bank could be padded to 20 with zero parities.

In the precise arbitrary-support model used in the moment result, a weight-one small support can be padded by a large coordinate but might obtain a different supplemental value under a completely general bank. Thus the above sphere bound applies directly to arbitrary banks that **ignore** the large columns (as all the moment constructions do). For completely general banks we can still restrict to the even subspace of small-prime vectors. Every nonzero difference there has weight 2, 4 or ≥6, so its encoded code has dimension 1525 and distance at least five. A sharper way to get back the lost bit is to count only radius-two balls **by systematic parity**: at a given even systematic vector u the centers in the even subspace can differ at zero or two systematic coordinates. These give 1+r+binom(r,2)+binom(1526,2) distinct supplemental strings above u. This exceeds 2^20 when r=20. Therefore **21 is necessary even when the bank can assign arbitrary columns to the large primes.**

The [22-read joint bank](./euler-row172-fixed-22-joint-cap-basis.md) supplies the matching upper endpoint of the bracket. The remaining gap is one bit for arbitrary linear banks under the stronger support requirement; neither endpoint is asserted sharp for the actual bad-tape family.
