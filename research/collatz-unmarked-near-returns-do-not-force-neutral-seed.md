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

## Arbitrary finite residue lists in one narrow height band

In fact a_0,…,a_r can be any finite list of residues modulo M; there are actual finite segments with these residues at named checkpoints, all checkpoint heights strictly increasing inside [n,(1+epsilon)n]. Between two checkpoints every positive-time height exceeds that segment's starting height. Intermediate heights need not stay inside the narrow band.

For a single desired transition, the affine maps E(x)=x/2 and O(x)=(3x+s)/2 generate a unit translation: E after O and O after E have the same slope and intercepts s/4 and s/2, respectively, so their quotient by composition is translation by −s/4. Inverses are realized by positive words because the common exponent K annihilates each affine action. Powers of that translation send any named residue to any other. Fix such a transition word V.

Prepend a multiple of K consecutive odd shortcuts and append a multiple of K even shortcuts. Both padding words act identically on residues. Their logarithmic slopes are integer multiples of K ln(3/2) and −K ln 2, whose ratio is irrational. For arbitrarily large nonnegative A there is a nonnegative B such that

    0 < log(slope(V)) + AK log(3/2) − BK log 2 < δ

for any δ>0: fractional parts of the first positive increment divided by K ln 2 are dense, and one rounds the resulting quotient down to get B. Choosing A sufficiently large absorbs all the finitely many internal deficits of V. The last all-even section only decreases toward the strictly positive final log surplus. Thus each block has every nonempty bare partial log multiplier positive and its final log multiplier in (0,δ).

Concatenate these finite words for the requested list, choose δ small enough that the product of their final slopes is below 1+epsilon/2, and impose the resulting dyadic cylinder and the odd starting residue by CRT. Actual carries are fixed for this finite construction, so sufficiently large seeds preserve all strict comparisons. Excluding the finite collisions as above gives the stated finite-path realization. This is a stronger obstruction even to a finite sequence of unmarked, comparable-height return receipts.
