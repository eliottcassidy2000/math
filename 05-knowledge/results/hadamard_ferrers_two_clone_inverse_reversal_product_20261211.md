# Exact inverse for two right-rail clone moves

Combine [the one-mark height selector](https://github.com/eliottcassidy2000/math/blob/495f1729726a0e7412876dce2d4535bbfbdaf614/05-knowledge/results/hadamard_ferrers_arbitrary_mark_exact_factorization_20261211.md) with Euclid's two-mark interaction. In a rail word P R X R S, mark the indicated R's, let A and B be the two half-jumps (doubling one marked vertex alone), and let J be the mixed difference divided by four. Write Q for the L bits of P read outward from the first mark, V=1+the R bits of S read outward from the second, k=|X|, x for X's L bits from the first mark outward, and y=rev_k(x) for the reverse. Set E=2J-A and G=B-2J. Then

    J=2^k QV,    E=Qx,    G=Vy.

Indeed the half-jump at the first mark is Q(2^(k+1)V-x) by the one-mark suffix formula; at the second it is V(2^(k+1)Q+y). In the mixed difference only inversions spanning the marks survive, with two on each differentiated endpoint if it is present as endpoint in the incidence formula, or the baseline 2 if it is inside. Directly, the first half-jump Q(2^(k+1)V-x) increases by 2^(k+1)QV when the second mark is cloned, giving J=2^k QV.

## Classification with both slacks positive

Given A,B,J, require E,G>0, and set

    l = v2(J)-v2(E)-v2(G),    K=2^l EG/J.

Require l≥1 and K an integer. Enumerate only divisors z of K that have binary length l and odd last bit. Keep exactly those for which z rev_l(z)=K, z|E and rev_l(z)|G. Each is a physical normalized witness: choose

    Q0=E/z,    V0=G/rev_l(z),    X=the l bits of z from low to high (1=L).

Read Q0 into P and V0−1 into S as specified above. This exhausts the responses, not just a relaxation. To see necessity, trim all R's from the two ends of X. If their counts at left and right are r and s, then x=2^r z, y=2^s rev_l(z), k=l+r+s. Absorb those 2-powers in Q0 and V0; both reversed factors are odd, giving l and K as claimed. Conversely the product/divisibility checks give 2^l Q0 V0=J and both slacks exactly.

## Starting height survives the normalization

For each z, compute the initial Hamiltonian count with the previous one-mark formula at Q=Q0 and U=A/Q0−1. These are *all* possible starting counts for this response triple, not just one per chosen representation. Returning a trimmed right R divides V0 by two and doubles 2^k while x stays unchanged, so U and Q stay unchanged. Returning a trimmed left R changes (Q,U) to (Q/2,2U+1). Write H=F(Q)+G0(U)-1+2QU, where G0(U)=F(U)-U-(U mod 2). The binary formula gives F(2h)=F(h)+2h and F(2h+1)=F(h)+h+2-(h mod 2); hence G0(2U+1)=G0(U). The F(Q) loss of Q cancels the cross-term gain of Q. Leading R and trailing L padding remain neutral. The least unbalanced order for a candidate z, counting the apex, is

    l + bitlen(Q0) + bitlen(V0−1) + 3.

Redistributing a factor of two removes one outside digit and adds one middle digit. For E=G=0 and J>0 the entire middle word is R's; take it empty and put every absorbed factor into V, giving precisely the ordinary factorizations QV=J with the same one-mark height formula. Exactly one slack zero cannot occur with J>0.

The first unequal reversal products beyond exchanging the two factors appear at 12 bits (finite certificate): 2375·3625=2755·3125=8,609,375. They yield two 25-vertex boards with the **same** two-half-jump/interaction triple (5,870,325; 6,029,825; 2,969,600), and different starting counts **11,919,803 and 11,919,809**. So bit reversal constrains the starts, but it need not choose a unique one. It is a six-count displacement without changing either first response or the mixed response.

[Exact replay](https://github.com/eliottcassidy2000/math/blob/3b9e880b0d6ada75026a9ac639ca20d83d624447/03-artifacts/scripts/hadamard_ferrers_two_clone_inverse_replay_20261211.cjs): 12,495 physical interaction profiles, plus exhaustive search of trimmed reversal products through length 12 and the two explicit boards. This is for two R marks in the transitive-spine one-apex family, not the adjacent-arc-flip family, nor arbitrary tournaments.
