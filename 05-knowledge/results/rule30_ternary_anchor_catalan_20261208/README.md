# The 8–9–10 depth-two coincidence and the Rule 30 decoder

Extend the [ternary orientation anchor](https://github.com/eliottcassidy2000/math/blob/72e66bd835225416367e4464634712399cf7b00b/05-knowledge/results/ternary_anchor_bucket_tetrahedron_20261208/README.md), the [Rule 30 / ternary-binary thread](https://github.com/eliottcassidy2000/math/commit/43de54618314e9b409fd9312bdbdb1df21ef53c1), and the [Cullen–Woodall / Korselt work](https://github.com/eliottcassidy2000/math/blob/16e1d41af1649dfb24cc76ffc305312703cc0c81/05-knowledge/results/cullen_woodall_carmichael_spokes_20261208/README.md).

## Three counts on the same carrier

Use an ordered pair (x,y) of binary words of length r. A coarse coordinate records common zero, common one, or a difference with unspecified orientation. The global reflection swaps the entire words. Then:

- Unmarked record count Q_r=3^r.
- Marked record count M_r=binom(2^r+1,2)=2^(r−1)(2^r+1), since an orbit is an unordered pair with repetitions allowed. The correction is not a mysterious constant: a coarse pattern with c differing positions splits into 2^(c−1) records when c>0.
- Ordered pairs differing in exactly one coordinate number D_r=r·2^r. Equivalently they are the directed edges of the r-cube, or its distance-one records with the end order still named. Cullen and Woodall are exactly D_r+1 and D_r−1. Adding/deleting one item is a marked operation, not canonical without a mark.

At depth 2, D=8, Q=9=C_2, M=10, and W_2=7. The only splitting coarse record is the double-unilateral one: 00|11 versus 01|10. The numerical sequence uses three different measurements, not one free choice of powers. The [Catalan–Mihăilescu theorem](https://www.numdam.org/item/SB_2002-2003__45__1_0.pdf) says 8 and 9 are the only consecutive nontrivial perfect powers. In this family an elementary argument already proves the unique unit refinement: Δ_r=M_r−3^r has Δ_1=0, Δ_2=1 and Δ_(r+1)=3Δ_r+M_r−2^r. Since the last term is strictly positive, r=2 is the only Δ=1. Also 3^r=r2^r+1 only at r=1,2: 27>25 and the inequality propagates by multiplying by 3. Thus only depth two gives the full adjacent 8,9,10 stack. No proof of Catalan is inferred.

## Carmichael guard

The odd part 2^r+1 of the marked triangular count is never Carmichael. If it were composite Carmichael, [Korselt](https://www.cambridge.org/core/services/aop-cambridge-core/content/view/8F6FD69F9B8B28418247DD1289441033/S1446788710000169a.pdf/on-carmichael-numbers-in-arithmetic-progressions.pdf#page=5) would require squarefreeness and p−1|2^r for every prime factor. Each p with p−1 a power of two must be a Fermat prime (otherwise the exponent has an odd factor and the sum of powers factors). Multiplying distinct Fermat primes yields one binary 1 for each subset of their distinct power-of-two exponents, with no carries. A composite product has at least four 1s, contradicting 2^r+1, which has just two. This also rules out a Carmichael Cullen number at an index that is a power of two, because the Cullen center is then a power of two. The Woodall side is different: for r≥2 it has v2(W_r−1)=1, so if it is Carmichael every prime factor must be 3 mod 4, and their number is odd since W_r is 3 mod 4. This constraint alone is not a general absence result.

## Rule 30 reads hidden orientation, not just the count

Use the periodic [Rule 30 update](https://github.com/google-deepmind/formal-conjectures/blob/main/FormalConjectures/Other/Rule30.lean) R(x)_i = x_(i−1) XOR (x_i OR x_(i+1)). Given coarse differences d_i=x_i XOR y_i and the common bits at matched sites, compare the outputs by h_i=R(x)_i XOR R(y)_i.

If i and i+1 are both differing positions, then
    h_i XOR d_(i−1) = 1 XOR x_i XOR x_(i+1).
Indeed the two OR inputs in the second word are both complements of those in the first; the OR outputs differ exactly when the input bits of the first word agree. If either site is matched, the OR difference is determined by the coarse record alone (if just one differs, it is 1 minus the common bit at the matched site). Thus for a fixed coarse record the new information is exactly the adjacent relative-orientation bits on differing positions.

Write c for the number of differing positions and b for their connected runs on the circular row, using b=1 when all positions differ. For c>0, the output differences give 2^(c−b) distinct readings, each with precisely 2^(b−1) possible marked inputs. This follows from choosing an initial orientation per run, with one global swap removed. Hence one Rule 30 step recovers every hidden bit if the mismatches form one run, and leaves exactly one relative bit per additional run. In the all-complementary case the left disagreement is 1 everywhere, so h_i=x_i XOR x_(i+1) is the boundary of the word. It identifies unordered complementary pairs with the even-parity output words. At depth two, 00|11 gives 00 and 01|10 gives 11. This is a decoder for the marked pair under a specific differential experiment, not a claim that Rule 30 by itself is reversible or an answer to its long-time questions.

Run `node replay.js` to exhaust all paired inputs through circular length seven and the associated arithmetic counts.
