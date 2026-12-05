# From p, p³, p²qr to arbitrary prime multiplicities

Write each positive integer as its prime exponent vector. Products add the vectors. The symbols \(p\) and \(p^3\) give unmarked singles and pure cubic packets. Allowing \(p\) makes representation of all integers immediate, so the informative question is whether a given vector packs **entirely into mixed packets**, or how many mixed packets one can pack before spending the residual exponents.

## An exact criterion for any anchor power and number of other primes

Fix integers \(a\ge2\), \(s\ge1\). A packet is \(p^a q_1\cdots q_s\) with all \(s+1\) primes distinct; the repeated prime is the anchor. Let \(N=\prod p_i^{e_i}\) and suppose \(\sum e_i=(a+s)m\). Then \(N\) is a product of exactly \(m\) such packets iff
\[
L_i=\max\!\left(0,\left\lceil\frac{e_i-m}{a-1}\right\rceil\right)
\le U_i=\min(m,\lfloor e_i/a\rfloor)\quad\text{for all }i,
\qquad \sum_iL_i\le m\le\sum_iU_i.
\]
If the total exponent is not divisible by \(a+s\), such a pure packing is impossible. The empty product case is immediate.

Indeed, if \(A_i\) is the number of slots anchored at \(p_i\), the other occurrences of \(p_i\) are \(d_i=e_i-aA_i\). They can occupy at most one place per slot not anchored there: \(0\le d_i\le m-A_i\). These are exactly the individual bounds, with \(\sum A_i=m\). Conversely choose integers \(A_i\) within the intervals summing to \(m\) and create that many anchor slots. Match satellite counts to slots by integral flow: each prime is allowed once per slot other than its own anchor slots, each slot requires \(s\) satellites. For a set \(K\) of at most \(s\) primes, its capacity across slots is \(m|K|-\sum_{i\in K}A_i\) and the individual bounds imply the demand inequality. For \(|K|\ge s+1\), every slot permits at least \(s\) primes from \(K\), so capacity is \(sm\), the total demand. These are all max-flow cut inequalities. A max flow thus gives a constructive factorization.

For \(a=s=2\), this is the exact \(p^2qr\)-only test. With one fixed anchor, the satellite pairing reduces to a loopless multigraph with prescribed degrees: total even and no vertex degree exceeding the sum of the others. With leftovers, include \((1-x_i)^{-1}\) and \((1-x_i^3)^{-1}\) for single and cubic packets, and a factor \((1-yx_i^2x_jx_k)^{-1}\) for each anchor \(i\) and unordered pair \(j,k\) distinct from each other and \(i\). Their product is the generating function for exact unordered packet counts by full exponent vector and number of mixed packets. Its coefficient of \(x^e\) is a polynomial in \(y\), whose largest degree gives the maximum possible mixed packing. A cubic packet can always be replaced by three singles, but selecting a pure mixed packing is genuinely restrictive.

## Why the square of 2184 is a triangle

The [cubic ζ(7) coefficient](https://github.com/eliottcassidy2000/math/commit/dce88fbe020abf541fc2242ba05c957cf1f7c476) is
\[
2184=3(27-1)(27+1)=2^3\cdot3\cdot7\cdot13.
\]
The only possible repeated-prime anchor in one mixed packet dividing it is 2. There are three choices of satellite pair, giving 84,156,364, and the complementary quotients 26,14,6 respectively. It cannot be packed entirely into mixed packets, because the total exponent is six. But \(2184^2\) has exactly three mixed packets in every pure factorization, and the exponent 6 at prime 2 forces all three anchors to be 2. The satellite degree-two multigraph on 3,7,13 must be the triangle. In particular
\[
2184^2=84\cdot156\cdot364.
\]
In fact its kth power can be packed solely into mixed packets iff k is even, and the unordered pure factorization is unique: each of those three packets occurs k/2 times. Necessity follows from \(4\mid6k\) and the anchor constraint; when k is even, the degrees at all three satellite primes are k, forcing equal multiplicities on the three pairs. More generally \(N=p^s q_1\cdots q_s\) with \(s\ge2\) distinct satellites has a pure \(p^2qr\) factorization of \(N^k\) iff \(sk\) is even. All \(sk/2\) anchors must be \(p\); the rest is a loopless k-regular multigraph on the s satellites. For \(1089=3^2 11^2\), no mixed packet fits at all: the support has only two primes. A reversal need not have a mixed packing.

## Exact divisor transfers in reversals

Write \(B+1=de\), \(d\ge3,e\ge2\). The [Sutcliffe construction](https://github.com/micah541/kaczynski-mathematical-works/blob/main/TJK/Sutcliffe.lean) is \(m=d-1,\ a=e-1,\ c=B-e\), and its valuation transfer is exact:
\[
c-a=e(d-2),\qquad (m+1)(c-a)=(B+1)(d-2).
\]
At base 120 we take \(d=e=11\): the factors are \(11\) and \(99\), and the extra factor \(d-2=9\) explains \(1089=121\cdot9\). At base 2183, choosing \(d=3,e=728=27^2-1\) makes the extra factor 1:
\[
2[727,1455]_{2183}=[1455,727]_{2183}.
\]
Here the product \((m+1)(c-a)\) is literally 2184. Alternatively \(d=84=2^2\cdot3\cdot7,e=26\) makes the mixed packet itself the multiplier plus one: \(83[25,2157]_{2183}=[2157,25]_{2183}\).

For any fixed base and \(2\le m<B\), all solutions are positive multiples of
\[
(a,c)=((B-m)/g,(mB-1)/g),\qquad g=\gcd(B-m,m^2-1).
\]
The digit bounds hold for at least one solution iff \(g\ge m+1\). This is the full local-to-global check in addition to the modular product. Prime \(B+1=137\) excludes a split outright: both positive factors are less than 137. The gcd criterion gives exactly two base-120 reversals, at multipliers 10 and 43, and 36 base-2183 reversals across 29 multipliers.

A second exact 1089 result: there are just two base-at-least-four reversals with \((m+1)(c-a)=1089\), namely the base-120 witness and \(2[362,725]_{1088}=[725,362]_{1088}\). To replay, let \(N=B+1\mid1089,\ d=m+1\mid1089\) with \(3\le d<N\), put \(\Delta=1089/d\), then \(a=\Delta(N-d)/[(d-2)N]\), \(c=a+\Delta\). Reject unless \(1\le a<c<N-1\) are integers. This gives exactly the stated two cases.
