# A literal zero can kill the band before it covers its windows

The [common projection problem](https://github.com/eliottcassidy2000/abstract-structures/commit/e2401fc33031c5d00e8c8cee6442c20e0d5e16f3) fixes the band family first and asks that the same projections kill all its window polynomials. A literal zero does two things simultaneously: it makes its extreme mark one, and it fixes its parity to zero. The second effect can remove an entire band before the vertex-cover problem is reached.

## Nine projections versus one literal zero

On the 17-site tape with literal 1 at site 1 and allowed lengths 1,2,4, the exact joint polynomial projection cost is nine as previously proved. But the exact **integer guard** cost is one literal zero, with exactly three options: sites 5,9,13.

For sufficiency all lengths at most 4 satisfy Delta^4 p=0; hence p is 4-periodic and a zero at any of those sites contradicts the literal 1 at 1. For uniqueness, a zero at an even site leaves the alternating parity tape (zero on evens, one on odds) available, with last band 2. A zero at a site congruent to 3 mod 4 leaves the period-four tape with ones exactly at 1 mod 4, of last band 4. In both cases an eligible window exists (for example a window starting at 4); a single zero cannot make two distinct same-length windows coincide, since their symmetric difference has at least two sites. The cap-three lift then gives a hot word. Without any added zero, the length-two band is available.

In general for all parity bands <=H, set P to the least power of two >=H. A pair of opposite literal parities at i,j makes the entire parity class Delta^H=0 impossible **iff** i and j have the same residue mod P. The rows of the Newton evaluation matrix on coefficients of degrees 0 through H−1 agree precisely then: the columns of degrees 1,2,4,...<H read all the corresponding binary digits. If the rows differ they are independent over F2 because both have a one in the constant column, so they can take opposite values. This is a parity-only characterization; fixed projected window geometry may further obstruct a lift.

## Remove the band restriction: an exact dyadic family

Set Q=2^k with k>=2, take Q+1 sites with arbitrary entries in {0,1,2,3}, and hold site 1 at literal 1. When **all** last bands are admitted, the unique smallest extra literal-zero guard is

    {2,4,6,...,Q},

of size Q/2. Thus one zero suffices for a bounded band palette but no bounded number suffices on the unrestricted dyadic family.

**Upper bound.** Pin those even indices to zero and leave site 0 arbitrary. On the first double difference the even-index rail becomes (b,0,0,...) with b=||x_0-1|-1| in {0,1}. This rail thereafter remains itself: equal endpoints give zero and adjacent integer endpoints give one, regardless of the middle. The apex depth Q is even, so its value is binary. This is the [two-step staircase read](https://github.com/eliottcassidy2000/math/commit/52c542c4cd81992d99bd1b76779f1916957cde93) at baseline zero.

**Lower bound.** For each even i=2,4,...,Q−2, place just a 3 at i in addition to the 1 at site 1, with every other entry zero. The reference parity has last nonzero Newton coefficient at degree Q−2: coefficients Q and Q−1 vanish, and Q−2 sees the even index i but not 1. Its last band length is Q−1, and the Lucas starts are 0 and 2. Only the latter is entirely extreme, so the apex is 2. This forces each such i to be among the literal zeros of any guard. There are Q/2−1 compulsory positions.

For the final extra position use two hot witnesses whose nonzero supports outside site 1 are {0,Q} and {3,Q}. For the first take x_0=1,x_Q=3. Its last band again has length Q−1 and only the start 2 contributes. For the second take x_3=3,x_Q=2. Its parity has last coefficient at degree Q−3, hence band length Q−2. The starts 0,1,2,3 are all Lucas starts. Literal 1 kills starts 0 and 1; the endpoint height 2 kills start 3; start 2 survives. Thus both witnesses have apex 2. Once all compulsory sites are fixed, any one extra zero blocking both witnesses must be at Q. This proves exactness and uniqueness without enumerating the tape space.

The dyadic argument uses literal-height witnesses, not just independent projections, and the upper bound works even with the free entries unrestricted on the indicated cap. Direct absolute differences checked 709 guard/witness instances through Q=256. No claim is made that the necessary literals occur in the prime array at those scales.
