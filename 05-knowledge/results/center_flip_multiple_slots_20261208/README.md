# Frozen slot readings: arithmetic barriers and large physical fibres

Follow-up to the [single-arc +12 repair](../center_flip_twelve_20261208/README.md). Here P_q counts ordered q-slot path covers, allowing empty slots, and H=P_1.

## The leading pair is an integral clock

In a strong one-apex tournament over an odd forward spine, reversing the middle apex contact changes the crossing polynomial by D(t)=sum d_i t^i. The d_i are -1,0,1; the two outermost contacts cancel, and every remaining signed vector is realizable by choosing the facing contacts independently. Set

    R(s) = sum_i d_i sum_k binom(i,2k)s^k.
    Delta F(s) = 2s R(s).

Then P_q is frozen exactly when R(1/q²)=0. Use the [Rédei–Berge expansion](../center_flip_twelve_20261208/README.md) or directly count odd cycles (each uses the apex). Ignoring the trivial zero vector, write L for the largest nonzero index. For L even the integer polynomial R has leading coefficient ±1, so no q>1 can be frozen. For L odd, orient the change so d_L=1; then the leading coefficient is L+d_(L-1)>0 for L>=3. An integer polynomial that vanishes at 1/q² has leading coefficient divisible by q², by the rational root theorem. So if readings q_1,...,q_m are frozen,

    lcm(q_1,...,q_m)^2 divides L+d_(L-1).

The crucial point is **one shared signed digit**, not a separate sign at each modulus. For P2 and P3 both frozen, L is congruent to ±1 mod 36 and L>=35. The degenerate L=1 has R=d_0+d_1 and changes no H if frozen. At L>=3 the leading sign also makes h=Delta H/2 positive if nonzero, by the binary weight calculation below; flip the whole sign for negative differences.

A nonzero P2/P3-frozen increment on *any* same-order board is divisible by 48, since (4s-1)(9s-1) divides Delta F(s)/(2s) in Z[s]. In the single-center model there is a stronger size constraint from the previous note. Write B_0=1 and B_i=2^(i-1) for i>=1, W_i=((3/2)^i+(1/2)^i)/2. For a positive half-increment h and L>=1, d_L=1 since B_L=sum_(i<L) B_i. Then

    ((3/2)^L - 3(1/2)^L)/2
      = sum_(i<L) (1+d_i) W_i
      <= sum_(i<L) (1+d_i) B_i = h.

At L=35 this already demands |Delta H| >= 1,456,128 after rounding to a multiple of 48. No number of extra mirrored vertices around the edit allows a small simultaneous repair.

## Exact carry search

At degree k the coefficient is

    c_k = sum_(j>=2k+2) d_j binom(j,2k) + d_(2k) + (2k+1)d_(2k+1).

Start with carry 0 for each q. Descend from the highest degree; add c_k to each carry and require divisibility by q², then divide before reading k-1. At k=0 require zero without division. This is exactly Horner evaluation at 1/q², not a modular proxy. All nine signed pairs are considered, with the top odd digit fixed at +1 by symmetry. The companion replay certifies:

* For P2 alone, at largest active index 5 one finds +12, and at index 9 the distinct positive changes are 156, 162, 168, 174. This includes genuine +6 modulo 12, though not +6 itself.
* For P3 alone or P2 and P3 together, no nonzero R in this model has active index <=1001. This is a finite statement, not a nonexistence proof. The joint arithmetic clock advances the next eligible L to 1007, so both slot readings cannot be frozen by a count-changing central move at order below 2020. If one exists later, the inequality above gives |Delta H| >= (3/2)^1007 - 3(1/2)^1007.

One physical +162 certificate is ABAABABBBABBAABAAABAABB -> ABAABABBBABAAABAAABAABB, changing exactly the middle contact. The counts are 4,629,821 -> 4,629,983; P2 remains 77,462,747,984. Mirrored padding works at every even order >=24.

## Mirror padding has an exact converse

For a fixed center edit using r sites on either side, attach an arbitrary left word u and right word w. Its crossing difference gains precisely t^r(b_w-a_u), where a_u records A's by distance from the right and b_w records B's by distance from the left. For r>0 its contribution to Delta H equals 2^r(b_w(2)-a_u(2)), since H=1+C(2)+C(0). Thus keeping the intrinsic increment, not just its residue, forces equality of the two binary integers and therefore a_u=b_w. In a strong word with both exteriors nonempty, the first site must be A and the last B. The polynomials then have full degree, so equality forces w=u* literally. In particular, the original +12 repair has no unmarked freedom to change one exterior without changing its increment. Conversely all mirrored choices retain both the increment and the frozen reading, exactly.

## Exponentially many distinct H at one P2 by composition

Take the +12 seed v=BAAAAABBBABAB, and pad it as A^j v B^j, j=1,...,k. Put x=2^j. Its lower Hamilton count is

    H_j = 8192 x² - 6837 x + 1353;

its upper count is H_j+12. To see the base formula, C_v(2)=2703, C_v(0)=3, a_v(2)+b_v(2)=9547; the exterior gives the quadratic term 8192(x-1)² and one additional adjacent crossing. In particular H_(j+1)>4H_j. Thus the increments of log count, lambda_j=log(1+12/H_j), satisfy lambda_(j+1)<lambda_j/2: log(1+t) >= t/(1+t), log(1+t)<=t, and H_j>12. Each lambda_j exceeds the sum of all later terms. All 2^k subset sums are therefore distinct.

Join the k chosen blocks in sequence, every cross arc pointing forward. Both H and P2 multiply: each labeled slot traverses the blocks in sequence, and restrictions and concatenation are mutually inverse even when a slot is empty. All 2^k resulting tournaments are of order k²+15k, have the same P2, and their H values are distinct. This is a physical fibre of size exp(Theta(sqrt(N))) at these orders, providing a lower bound on the maximum fibre size. The components are strong but the full join is not. The counts are multiplicative samples, not a consecutive interval or a Chan–Pak selector.

The two complementary lessons: a single local edit is rigid as soon as it must serve two observers, while sequential composition builds many distinct global counts invisible to one observer.
