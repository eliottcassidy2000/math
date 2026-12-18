# The one-cut itinerary law for a dyadic Collatz band

This supersedes the numerical minimum-band and multiband quotas from [the convex width test](https://github.com/eliottcassidy2000/math/commit/9673692c1b680ae1bc8c866469b97e7b798bfd25) and [the mandatory-exit test](https://github.com/eliottcassidy2000/math/commit/47dfc34c1dbf8b623f5ab38190f01d692077835b). Its decisive point is to count all surviving parity words **before** distributing any budget among gaps.

For a real a≥3, let I=[a,2a). Extend the in-band odd Collatz step to all real x in I by dividing 3x+1 by the unique power of 2 putting the output in I. Then the number of odd integers that really follow the accelerated map and stay in I for r steps is strictly less than

    r+1+a/3^r.

Consequently a positive primitive cycle with n odd sites in this band and e exits must obey

    n < (e+1)r+1+a/3^r       for every integer r≥0.

## Why the schedule has at most r+1 words

The real extension has only the two branches with exponents 1,2, separated at 3x+1=4a. Each is strictly increasing. Their images are disjoint, since the first is at least (3a+1)/2 and the second strictly below that value. The whole real extension is therefore injective, even across the one cut. Each iteration pulls that cut back to at most one point. Inductively the initial interval has at most r+1 half-open pieces of constant length-r word: the only candidate new subdivision is the unique preimage of the cut under the r-th iterate. A cut at an old boundary creates no extra piece.

For one such word let A be its total halving exponent. For any valid integer trajectory along it, 2^A=(x_0/x_r) product_i(3+1/x_i) >3^r/2. If two odd integer seeds follow it and remain odd integers after r steps, their initial difference is a multiple of 2^(A+1): subtract the two affine compositions, use gcd(2,3)=1, and use the fact that their final difference is even. Their spacing is thus at least 2^(A+1)>3^r. A piece of length b with at least one seed has fewer than 1+b/3^r seeds, using this strict spacing (the case of a singleton is immediate for a positive-length piece). Summing the lengths of all pieces once gives the claimed bound. Among the n band sites in a primitive cycle, at most er have an exit in their next r steps, by covering the r predecessor positions of each exit and using distinctness of orbit sites. This proves the population inequality.

## Consequences for the 447 listed periods

Use [Banthia's length list and trajectory inputs](https://github.com/anotb/collatz-density/blob/main/cycles/README.md), and the same [exact rational-log intervals](https://github.com/eliottcassidy2000/math/commit/9673692c1b680ae1bc8c866469b97e7b798bfd25). With k odd sites, s outside the minimum band, and D/S a lower bound on h log 2-k log 3 (notation of that replay), we have e≤s and m<kS/(3D). Hence

    s > [(k-r-1) · 3^(r+1) D - kS] / [(r+1) · 3^(r+1) D].

For an exact integer replay, for each of the 447 rows and each r=0,...,89, take floor of the right side plus one when the numerator is nonnegative, and maximize. The minimum result across rows is **117,642,787,291,118** outside-band odd sites, attained as a bound at r=35 on the shortest candidate. The minimum fraction across rows exceeds 2.5916%. This is about 2.6 times the earlier shared-width lower quota. It is not a period exclusion.

For the multiband statement, the same exact log intervals give m<3^69 in every row. For band j choose r_j=ceil(log_3(2^j m)), so r_j≤70+cj for c=log_3 2. Its population is less than (e_j+1)(70+cj)+2. Keep the same mandatory-rung accounting: if J is the top band and B=J+1, then B≤E and sum_j j e_j ≤ EJ-J(J+1)/2. Now the extra sum_j j from the added survivor term cancels that triangle exactly. Thus

    k < 70E+72B+c EJ ≤ 142E+c E(E-1).

Use c<631/1000, k≥4300088629776831, and the fact that 142000E+631E(E-1) is below 1000k at E=82551208, but reaches it at E=82551209. Hence **at least 82,551,209 actual band-changing edges** are forced on all listed periods. The exact checks are just BigInt arithmetic.

The archive's [one-out-edge affine maps](https://github.com/eliottcassidy2000/math/commit/b35f091b5605e8b065fd749a8e9014a75e50051c) provide the band map, the [signed parity residue work](https://github.com/eliottcassidy2000/math/commit/246ccb871fdd758b81bd2002dba09ec60799b470) marks the endpoint divisibility, and the [Pell first-hit phase proof](https://github.com/eliottcassidy2000/math/commit/68b88ebc504e7328ab3f78e8b1446e05c49c2983) supplies the operational analogy: pull back the cut, count the surviving cells once, and keep the mark identifying their return.
