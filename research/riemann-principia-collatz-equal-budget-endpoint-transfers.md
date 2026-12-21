# Equal-budget Collatz endpoint transfers

**Exact finite result.** Moving h units of valuation budget from one letter of a length-r accelerated Collatz word to another changes a predictable number of least-significant ternary endpoint digits. The two words can share an actual positive odd endpoint exactly when the transfer is a multiple of 2·3^j, with j the later changed letter, indexed from zero. This also gives an explicit family of exponential same-depth inverse fibers with the *same total valuation*. It does not prove that a given orbit ever acquires a smaller predecessor.

## Sources and archive bridge

[Principia's public frontier](https://github.com/PrincipiaMathOrg/collatz/blob/main/agent-code/collatz-frontier/most_promising_approaches.md) identifies stationary inverse-fiber extinction as a strong-induction equivalent of Collatz. Its [ledger](https://github.com/PrincipiaMathOrg/collatz/blob/main/agent-code/collatz-frontier/result_ledger.md) distinguishes fixed-depth inverse envelopes from the uncontrolled moving minimum. This note adds a statement about which competitors can even enter an endpoint fiber. [Euler's signed cooling law](collatz-signed-cooling-common-exit-ternary-gluing.md) compares opposite signs and different ascent lengths; here the sign, number of odd steps, and total dyadic budget are all held fixed. The fixed-total mark is analogous to the [hidden cut trades](riemann-hidden-pairs-eleven-rigid-central-layer-flex.md) that preserve the bank length while changing named choices. In Ferrers language this is moving units from one row to another without changing total area; the ternary carry measures which late changes can really remain invisible.

## Local law, with exact valuation letters

Write the word as positive integers a_0,…,a_(r−1), its prefix sums as A_l = sum_(i<l) a_i, and the carry as

    C = sum_(l=0)^(r−1) 3^(r−1−l) 2^A_l.

An odd positive endpoint z, sufficiently large, admits the word iff 2^A_r z ≡ C mod 3^r. For sufficiency, reverse the affine steps: the congruence guarantees integrality of (2^a_(r−1) z−1)/3 and leaves the preceding congruence after dividing by 3. Every reversed input is odd, hence all listed valuations are exact, not just lower bounds. Positivity holds for all sufficiently large members of the odd endpoint class.

Let i<j. Increase a_i by h>0 and decrease a_j by h, keeping a_j−h positive. Exactly A_(i+1),…,A_j increase by h. Thus

    C'−C = (2^h−1) 3^(r−1−j) Σ_(l=i+1)^j 3^(j−l) 2^A_l.

The sum is a unit mod 3 because its last term is a unit and all other terms vanish there. The same valuation formula holds for the reverse edit by exchanging words. The endpoint residues therefore agree in exactly min(r, r−1−j+v_3(2^h−1)) ternary digits (capped at r). For odd h the additional valuation is zero; for even h it is 1+v_3(h), from 2²−1=3 and the usual factorization of powers. Full endpoint agreement is consequently equivalent to 2·3^j dividing h. In particular a unit transfer ending at the last valuation letter changes even the endpoint digit modulo 3. A budget cap A forces j≤log_3((A−r)/2) for any nonzero two-letter transfer that secretly preserves the full endpoint class, since the donor alone needs at least h extra units above the all-ones baseline.

## Independent switches and cost

Use r=2k letters and pair positions (0,1),(2,3),…,(2k−2,2k−1). On pair t put (1, 1+h_t), with h_t=2·3^(2t+1) and t starting at zero. Switch that pair to (1+h_t,1) or leave it as it is. All 2^k words have the same length, the same total rate, and the same odd endpoint progression modulo 2·3^(2k). Every sufficiently large endpoint in the progression therefore has at least 2^k distinct positive same-depth predecessors, each using the same total valuation. Two distinct words cannot name the same predecessor because exact valuations are determined by iteration. Switching any pair earlier increases the carry, hence lowers its predecessor when all other marks are fixed.

The exact total is A=2k+3(9^k−1)/4. Among k independently switchable *disjoint two-letter* transfers this is the least total valuation budget, even if more letters are allowed: sorting the later indices gives j_t≥2t+1, and each disjoint pair demands at least the baseline two units plus its transfer magnitude. This minimum is for the disjoint two-letter construction, not a bound for all large inverse fibers. The natural next test is whether overlapping transfers can cancel ternary carries at lower total cost while retaining the first-drop or inverse-minimum mark.

## Overlapping unit transfers reduce the cost to A=r+4

For every r≥3, use the two exact words

    a = (1,3, 1 repeated r−3 times, 3)
    b = (2,3, 1 repeated r−4 times, 2,1)   if r≥4
    b = (2,4,1)                           if r=3.

Both total r+4, and their final valuations differ by two. In terms of numbered prefix indices l, the difference 2^B_l−2^A_l is 2 at l=1; it is 2^(l+2) for 2≤l≤r−2; and it is 3·2^(r+1) at l=r−1. Therefore

    C_b−C_a = 2·3^(r−2) + Σ_(l=2)^(r−2) 3^(r−1−l) 2^(l+2) + 3·2^(r+1)
            = 18·3^(r−2) = 2·3^r.

For the geometric sum use 3−2=1, including the empty sum when r=3. Thus the words share one positive odd endpoint progression, and the predecessor for b is exactly **two smaller** than the predecessor for a. In particular, any actual orbit exhibiting the a word already carries a strict same-depth inverse-minimum witness (except a nonpositive alternative, which cannot happen for positive integer starts here: both starts are odd and a cannot start at 1 or 3 with its first two valuations 1,3). It is a named positive coalescence, not an assumption that arbitrary bad orbits contain this word. At r=3 the least positive odd shared endpoint is 11, giving starts 51 and 49.

This shows why the single-transfer modulus cannot be multiplied into a barrier for arbitrary valuation rearrangements. One unit is moved from the last letter to the first, and one from that same last letter to the penultimate letter. Their carry changes cancel exactly after using 3−2=1. A finite composition scan at depths 3 through 10 found no pair with different last letters at a smaller budget; only the displayed upper bound is proved all-depth here.

## Field-clock stress test: width, not number

[Hadamard's multiple-clock model](https://github.com/eliottcassidy2000/math/blob/b16d679a8525b76593223e7f459401a2dc05a2ac/research/hadamard-principia-collatz-effective-multiple-field-clocks.md) allows a degree-d Boolean observation, total binary field dimension D and a w-bit binary counter. Suppose such a physical-time observation realizes any one of the exact k-switch words, including the odd endpoint. Then

    2^w Σ_(j=0)^d binom(D,j) > 2·3^(2k−1).

Proof: the largest marked valuation is 1+2·3^(2k−1) in either switch position. Its shortcut parity segment has at least L=2·3^(2k−1) zeros followed by a one. Work backwards from that one in increments Q=2^w, so the binary counter is fixed. One increment acts linearly on the D field bits. Substitution by a linear map preserves the binary multilinear polynomials of degree at most d (after reducing x_i²=x_i), a space of dimension N=Σ binom(D,j). Cayley–Hamilton applied to that substitution gives a recurrence of length at most N on this fixed-counter subsequence. If L≥QN, the preceding N output bits all vanish, forcing the following bit to vanish as well. This is a contradiction. Neither coprimality nor maximality of the field clocks is required for this lower bound.

Thus at bounded counter width, fixed-degree field **width** must grow at least as a constant times 9^(k/d), independent of the number of clocks. With counter width unrestricted, the result is a tradeoff, not an obstruction to a bounded number of clocks or a proof that the Principia lower ray is outside their class. Also, an independently parameterized family of inverse predecessors is not one infinite forward trajectory; the two claims must stay distinct.
