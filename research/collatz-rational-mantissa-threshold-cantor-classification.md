# Exact rational Collatz cuts are Cantor phases, but adjacent ladder cuts are not

**PROVED for the exact per-step rational threshold test.** The classification concerns all sufficiently large integer inputs on the two signed shortcut rails. It does not assert that every allowed anomaly is encountered by a single orbit.

[The integer threshold ladder](collatz-exact-convergent-mantissa-window-balance.md) replaces (3x+s)/2 by 3x/2 inside the threshold floor at odd x. We classify precisely when a *single rational cut* admits the same replacement for both signs, then test when doubling the cut preserves it.

## 1. Exact threshold and anomaly addresses

Let the cut be c>0 rational. Its boundary levels are c3^h; replacing c by a power of 3 times c merely reindexes the same levels. Thus write c=a/b with gcd(a,b)=1 and 3 not dividing b after absorbing its power of 3 in the index. At an odd source x, crossing the level c3^(h+1) compares x+s/3 with 2a3^h/b. Let r_h=a3^h mod b, with 0<=r_h<b, and Q_h=floor(a3^h/b). The threshold is 2Q_h+2r_h/b. Its only possible anomalous odd source is x=2Q_h+1, at distance at most 1/3 from the threshold. With the convention that equality is above the boundary:

    plus changes the comparison iff b/2 < r_h < 2b/3;
    minus changes the comparison iff b/3 < r_h <= b/2.

The endpoints b/3 and 2b/3 cannot occur since 3 does not divide b. Each listed source grows with h, and the orbit of r_h under multiplication by 3 modulo b is periodic, so any anomaly residue produces infinitely many arbitrarily large input counterexamples. For all large x, negative or small bounded boundary levels cannot change the comparison. An equivalent exact anomaly address, for h>=1, is

    b x = 2a3^h + b − 2r_h, hence x = 1 − 2 b^(−1) r_h mod 3.

Thus the *correction event* and a ternary residue are tied together. This does not make residues independent of mantissa-window hits.

## 2. Cantor classification and rigidity of one doubling

Let C be the middle-thirds Cantor set, using ternary expansions with digits 0 and 2. Since b is prime to 3, a noninteger reduced fraction with this denominator never hits a ternary endpoint. Its fractional phase is in C exactly if every iterate under multiplication by 3 modulo one avoids the middle third. By §1 this is equivalent to the replacement being exact for both signs at all sufficiently large odd sources. For instance c=1/4 is safe (ternary .020202…), while c=1/7 visits both halves of the middle third and fails on both signs at some levels.

However c and 2c cannot both be safe unless c is triadic (its reduced denominator is a power of 3). To prove this after normalizing the denominator as above, put u_i={3^i c}, v_i={2·3^i c}=2u_i-e_i, where e_i=floor(2u_i) is a binary carry. If both phases are safe, write a_i=floor(3u_i) and b_i=floor(3v_i), both in {0,2}. The identity gives

    b_i = 2a_i − 3e_i + e_(i+1).

If u_i<1/3 then a_i=e_i=0 and the even digit b_i forces e_(i+1)=0. If u_i>2/3 then a_i=2 and e_i=1, so b_i=1+e_(i+1) forces e_(i+1)=1. Thus all carries, and therefore all digits a_i, are constant. The only resulting phase in [0,1) is zero. Conversely triadic c is, up to a power-of-3 shift, an integer cut, and both it and its double are safe. The exceptional real Cantor endpoints do not affect the normalized rational comparison. For instance doubling 1/4 gives c=1/2; the minus rail fails exactly at x=3^h for large h, while the plus rail is still exact.

## Consequence and limit

A single new rational shift can be used in the exact floor cocycle inherited from the integer ladder. But an all-input, both-rails, carry-free ladder taking c,2c,… cannot start from any genuinely nontriadic rational shift, even when its first cut is exact. New windows at such shifts need to retain the named anomaly addresses above, or use a different cancellation mechanism. The proof does not rule out long safe stretches along a particular orbit.
