# Exact finite-depth rounding law for separated ticket banks

[Weil's full spectrum](https://github.com/eliottcassidy2000/math/blob/7f38ebabe5dc08ead363dc4b1cace6073216a5af/research/gilbreath-ferrers-ticket-hole-spectrum-and-optimal-rounding.md) allows infinitely many rows of spend digits. Impose a hard limit of h≥1 digit rows instead. In the same separated regime r<1/(N+1), retain the K distinct sorted digits 0 through N, with adjacent gaps g_j. The attainable points end at 1−r^h; include a one-sided deficit also on the final interval (1−r^h,1]. The complete lengths between these points, with that final interval included, are

    r^d L_j + r^h,  each K^d times,   0 ≤ d < h,
    r^h once,
    where L_j=(1−r)g_j/N−r.

Proof: compare two successive digit words when the first carry is at zero-based index d. The old word uses maximal trailing digits and the new word uses zeros. The two infinite completions are r^d L_j apart; forbidding the tail after h rows moves the old endpoint left by exactly r^h and leaves the new one fixed. There are K^d choices of prefix. The last word leaves one more interval of length r^h. Thus the missing tail adds the same padding to *each* carry gap, not just at the end. In particular the worst rounding deficit is max_j L_j+r^h.

The same optimum ticket bank from the infinite model remains optimal for every finite depth h and every tolerance u. At fixed cardinality K, the share rounded down within u is the sum of min(u,length) over this finite length list. At each depth that is a concave sum in the integer gaps g_j with fixed total N, so balanced gaps maximize it. Enlarging a smaller digit set to maximum cardinality cannot make any finite-depth budget worse; the balanced maximal set is realized by Weil's explicit ticket bank. Therefore it also minimizes every positive moment simultaneously, with exact moment of order s>0

    [r^(h(s+1)) + Σ_(0≤d<h) K^d Σ_j (r^d L_j+r^h)^(s+1)]/(s+1).

The additional tolerated deficit due solely to the depth cap is at most r^h pointwise, for any bank: truncate an optimal infinite expansion after h digits, losing at most the geometric tail. This is a finite resource bound on deterministic time sharing, not an assertion about observed primes.
