# The crown deck clock is exactly height-one vanishing at 1

**Proved.** The [unmarked crown decoder](https://app.slack.com/archives/C0CR5PHT4LR/p1797065225799809) recovers the entire indexed-invisible tournament word if given all sizes. But even for a paired subfamily on 10k+2 vertices, its first separating size can be of order at least sqrt(k/log k). The exact obstruction is the multiplicity at 1 of a polynomial with coefficients in {−1,0,1}. This is a stronger delay for this *restricted* probe, not an improvement of the [complete-deck Thue–Morse result](https://github.com/eliottcassidy2000/math/commit/758037f0c416b7a3bf3626f5a5849d937eabf808).

## Move in pairs so the full prefix multiplier stays fixed

Use the two five-vertex seeds A and B from the [indexed-invisible cube](https://github.com/eliottcassidy2000/math/commit/63f5fecd30a181a40c35a443b2243ec44906d2ef). Let a slot be of type 0 if its two modules are AB and of type 1 if BA. Join k such slots in transitive order and wrap by the same two outer vertices. The tournaments are strong and distinct for different words, with identical indexed mask law and score multiset. Each has exactly k A and k B modules.

Write T_A=1+5x+10x²+7x³+2x⁴ and T_B=1+5x+10x²+7x³+x⁴ for the transitive-subset polynomials. The unwrapped crown polynomial contribution of one pair is

    Q_0 = 3+2T_A,    Q_1 = 2+3T_B.

The factor passed to the next pair is always T=T_A T_B. Consequently the difference of the two full crown polynomials for words u,v is

    (1+x)(Q_1−Q_0) D(T(x)),
    D(z)=sum_(i=0)^(k−1) (u_i−v_i) z^i.

The known wrapper offset in the deck cancels, and 1+x retains the optional outer source. Here Q_1−Q_0 has order exactly 1 at x=0, with coefficient 5. Also T(0)=1 and T'(0)=10. Thus if D≠0 has multiplicity nu at 1, the first nonzero crown coefficient is at x^(nu+1). The **first separating ordinary crown size is exactly 5+nu**, counting the strong four-vertex core. It has coefficient 5·10^nu·[ (z−1)^nu ]D in the Taylor expansion at 1. For example D=1−z−z²+z³ is realized with four paired slots, and the first separating crown has seven vertices in tournaments of order 42.

Conversely every nonzero height-one polynomial of degree <k occurs, by giving a +1 position the bits (1,0), a −1 position (0,1), and any zero position equal bits. So the observer horizon on this paired family is exactly 5 plus the largest possible multiplicity among such polynomials, not just bounded by an analogy to Littlewood coefficients.

## Many invisible moments, and the matching sparse limit

To construct a late collision, map all 2^k binary words to their first r binomial moments

    (sum_i u_i binom(i,j))_(j=0)^(r−1).

Coordinate j ranges from zero to binom(k,j+1). Thus there are at most

    product_(j=0)^(r−1) [1+binom(k,j+1)]
    ≤ 2^r k^(r(r+1)/2)

different signatures. Taking r=floor(c sqrt(k/log_2 k)) with a sufficiently small fixed c makes this less than 2^k. A colliding pair has nu≥r. For the converse, divide out any initial power of z from D so the constant coefficient is ±1 and use the [Borwein–Erdélyi–Kós restricted-coefficient bound](https://www.cecm.sfu.ca/~pborwein/PAPERS/P122.pdf#page=8): the multiplicity at 1 is O(sqrt(k)). Hence the worst crown horizon lies between the two square-root scales, and closing their logarithmic gap is a precise height-one polynomial question.

If each candidate word uses at most s type-1 pairs, all crown counts through size s+5 suffice. Indeed equality through that size gives equal binomial moments j=0,...,s. The zeroth moment gives an equal number t≤s of occupied slots; moments up to t give their power sums by a triangular basis change. Newton identities then recover the multiset of occupied indices, so the two words are the same. Thus a sparse observation problem has a linear-in-s bound even when the full cube has much slower recovery.

The physical tournaments keep their full indexed path masks throughout. Other induced deck types may separate a paired word earlier than the crown family, so the stated square-root lower bound cannot be substituted for the complete-deck threshold.
