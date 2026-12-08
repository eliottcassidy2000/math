# One arc is enough: a physical +12 repair invisible to the two-slot count

A companion to the [Pythagorean apex and frozen-slot note](../pythagorean_apex_and_slot_cancellation_20261208/README.md).

## Construction

Over a forward transitive spine, write A for a vertex beaten by the apex and B for one beating the apex. Write u* for reverse-complement. Replace the central word

    BAAAAABBBABAB -> BAAAAAABBABAB

inside u (central word) u*, for any nonempty u starting A. Both tournaments are strong (there is a directed spanning cycle through the apex from first to last). Only the central apex arc changes, and the symmetric boundary polynomial a+b stays fixed: a records A positions by distance from the right and b records B positions by distance from the left. Their changes are opposite monomials at the central site. The individual boundaries are not fixed.

Put C(t)=sum t^(j-i-1) over an A at i before a B at j. The exterior variation is t^6(b_(u*)-a_u)=0 when composing the central block with the two exterior words. Equivalently every exterior A removed from the contribution at the flipped vertex has a mirror partner B that adds the same term. The internal difference is -t^2-t^4+t^5, from the signed difference between B sites on the right and A sites on the left. The odd-cycle polynomial F(s) is 1 plus the linear substitution taking t^i to 2s E_i(s), where E_i(s)=sum_k binom(i,2k)s^k: every directed cycle uses the apex, and an odd cycle chooses an even number of interior sites. This gives

    Delta F(s) = 2s(4s-1)(s+1).

That is one fewer directed triangle, three more directed 5-cycles and four more directed 7-cycles. By the [Rédei–Berge odd-cycle expansion](https://arxiv.org/html/2412.10572v3#S3.SS4.Thmcorollary19), the q-slot count with empty slots allowed is q^N F(q^-2). Thus Delta P_q = 2q^(N-6)(4-q^2)(q^2+1): at q=1 we gain 12 paths, at q=2 nothing changes, and at q=3 the edit is visible. This holds at every even N >= 16. Independent subset-last DP gives 20,447 -> 20,459 with common P2 = 15,772,208 at N=16. It replaces the earlier *conditional* six-seam combination; no assumption of additivity across seams is needed.

Two flips suffice at every even order >= 12: use the same mirrored exterior around BABABABAB -> BAAABAAAB. The edits are at sites 3 and 7 of the central word; opposite signed changes in a and b leave a+b unchanged. The internal Delta C differs from the single-flip one by -2+2t, killed since E_0=E_1. With u=A the exact replay gives 1,141 -> 1,153 with common P2=160,240.

## All-order obstruction and finite search for a specified increment

A single flip preserving a+b must be at the spine center. If the two sides each have r sites, the crossing polynomial changes by D(t)=sum d_i t^i, where d_i is the difference of two indicators, hence -1,0,1, for i=0,...,r-1. For a strong word first A and last B cancel the outermost coefficient, so d_(r-1)=0. Conversely choose the facing left A and right B indicators independently at each interior distance to realize any such signed vector, with the outermost sites supplying the spanning cycle. Thus the constraints below are exact for this model.

For P2 equality, sum d_i W_i=0 with W_i=E_i(1/4)=((3/2)^i+(1/2)^i)/2. The half-increment h is sum d_i B_i, B_i=E_i(1), so B_0=1 and B_i=2^(i-1) for i>=1. Up to order 14 only the first five coefficients can be nonzero. Scaling the W_i by 16 gives 16,16,20,28,41; modulo 4 forces d_4=0. Dividing by 4 and reducing modulo 4 forces d_2=d_3, then 4(d_0+d_1)+12d_2=0 forces d_2=d_3=0 since |d_0+d_1|<=2. Thus d_0=-d_1 and h=0. Order 16 is sharp for a nonzero increment in this strong marked model.

There is also a bound independent of tournament order. Flip the sign of all coefficients if needed so h>0, and let L be the largest nonzero index. For L>=1, B_L=sum_(i<L) B_i, so d_L=-1 would give h<=0. Consequently d_L=1 and h=sum_(i<L)(1+d_i)B_i. Since W_i<=B_i, the exact equality for the frozen reading implies

    ((3/2)^L - 3(1/2)^L)/2 = sum_(i<L) (1+d_i) W_i <= h.

The equality follows by summing two geometric series. In particular L=O(log h): for a specified increment, every relevant coefficient lies in a bounded central neighborhood, regardless of the exterior. The converse realization above turns this into a finite decision procedure for any proposed increment in the strong center-flip model. For +6 we have h=3; at L=5 the left side already exceeds 3 and it increases thereafter, but L<=4 was ruled out by the five weights. Finally fixed P2 requires an increment divisible by 6, since Delta F/(2s) is integral and divisible by 4s-1, giving a factor of 3 at s=1. Thus 12 is the globally smallest positive change **in this one-arc model**, not merely the smallest at order 16. The earlier +6 witness keeps P2 fixed but is not a single flip preserving a+b. This is not a universal Chan–Pak move.
