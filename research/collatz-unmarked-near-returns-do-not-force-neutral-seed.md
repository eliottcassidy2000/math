# Unmarked near-returns do not force a neutral Collatz starting receipt

**PROVED on both signed shortcut rails.** For every M coprime to 6, every residue a mod M, and every real epsilon>0, there are arbitrarily large positive starts n in that residue with a genuine finite Collatz segment satisfying:

* the endpoint is n mod M;
* every positive-time height in the segment exceeds n, and no height repeats;
* the endpoint is less than (1+epsilon)n.

Thus even an arbitrarily fine unmarked prime-to-six return, coupled with a comparable absolute height and no intervening descent below the start, does not force a starting fixed-point receipt. This does not concern arbitrary infinitely repeated returns on one seed.

## Proof: erase the modular action without fixing the head

This tests [the neutral macro fixed-point inference](collatz-neutral-macro-return-forces-fixed-point-seed.md) after forgetting the named macro language. On height x, either shortcut branch is an affine permutation modulo M once its parity is prescribed: the even slope is 1/2, and the odd slope is 3/2, with intercept s/2 for rail s. This yields two different affine actions for the two signs, but a common exponent that kills both actions.

Put L=lcm(ord_M(2),ord_M(3)) and K=ML, using K=1 if M=1. For every prescribed parity word its affine slope A satisfies A^L=1 mod M, so its L-th iterate is a translation. Repeating that translation M times gives the identity. In particular any word repeated K times returns every residue, not just a fixed-point seed.

Choose a rational approximant o/t to alpha=ln 2 / ln 3 from above, with 0<o<t and 0<o ln 3−t ln 2<ln(1+epsilon/2)/K. Upper convergents of the irrational alpha give these (their numerator error |o−alpha t| tends to zero). Begin with any length-t binary word with o odd letters. Rotate immediately after a position of minimum cumulative log multiplier. Since the total log multiplier is positive, the resulting word has every positive-time bare partial log multiplier strictly positive: no nonempty product of the form 3^b/2^c with c>0 equals one. Repeating it K times preserves positivity of every partial log multiplier and yields a final slope between 1 and 1+epsilon/2.

The repeated word has its own dyadic parity cylinder, independent of the prescribed residue a mod M. Combine by CRT. The actual height at each fixed step is its bare slope times n plus a fixed signed carry, so all heights after the start exceed n for sufficiently large starts in the progression. The endpoint is less than (1+epsilon)n for the same reason. Distinct time indices have distinct slopes (equality would force equal powers of 2 and of 3 on the two sides). Therefore each pair of time indices eliminates at most one seed as a height collision. Removing these finitely many seeds leaves an infinite arithmetic progression with finitely many omissions. This proves the claim.

## What survives of the macro inference

When M=Q^(d+1) is prime to six, choose any residue outside the macro's neutral class. The construction above gives the strongest unmarked return at that precision and still avoids the neutral class. There is no contradiction: the constructed word is not constrained to the specific nonnegative-break macros whose displacement has a no-wrap sign certificate. An inference on a single orbit needs a mechanism forcing such a language or constraining the ordered carry; matching endpoints and a small relative height change alone do not do it.
