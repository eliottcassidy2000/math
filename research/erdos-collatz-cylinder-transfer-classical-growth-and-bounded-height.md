# An inverse Collatz layer transfers to every dyadic cylinder

**Result.** In each fixed parity cylinder, for every sufficiently large H, there are at least c·1.302053^H positive starts with exact shortcut first-hit time H for 1. For either parity of that first-hit time, at least c'·X^0.84 starts at most X in the cylinder are certified. The constants can depend on the cylinder. These are transfers of classical exponents, not improvements to the classical global bounds or a proof for all starts.

Write T(n)=n/2 for even n and (3n+1)/2 for odd n. A cylinder is n=r mod 2^k, with 0<=r<2^k. Let s be the number of odd steps in its length-k prefix and b=T^k(r). On the cylinder T^k(r+2^k u)=b+3^s u. In particular it suffices to route from a value y>b, y>2 and y=b mod 3^s. Use the one-odd-step repair of [Euler's fixed first-hit fibers](euler-collatz-exponential-fixed-first-hit-fibers.md), extending it to **all** anchors in a classical inverse layer, including the even ones.

## Transfer at fixed first-hit time

Use the entire inverse layer T^{-h}(5). Every member q is a positive unit modulo 3: multiples of 3 cannot leave that congruence class under T. Since 5→8→4→2→1, q first reaches 1 at h+4 (otherwise it could not later reach 5). For a fixed D=2·3^s+1, choose m in [2,D] by
```
2^(-m) = q - 3 b 2^(-D)  (mod 3^(s+1)).
```
There is exactly one choice, because 2 generates the units modulo each power of 3 and the right side is a unit. Set a=(2^m q-1)/3 and y=2^(D-m)a. Then a is odd, y=b mod 3^s and T^D(y)=q. The intervening route consists of D-m halvings, one odd step and m-1 halvings. In particular y is at least q. For q>max(b,2), the lift n=r+2^k(y-b)/3^s is positive and first reaches 1 at k+D+h+4: an earlier entrance into 1↔2 before the anchor would make q>2 impossible. The key observation for even anchors is that m=D-v2(y), so y recovers q exactly. No removal of even anchors or pigeonhole loss is needed. At most max(b,2) anchors are discarded.

Let h=H-k-D-4. Apply [Applegate–Lagarias, Density Bounds I, Theorem 1.1](https://websites.umich.edu/lagarias/doc/applegateI.pdf#page=3) at a=5; each layer has at least 1.302053^h anchors once h is large enough. This proves the exact-time bound. The finite layer inequality itself holds at every h, with only the stated subtractive loss, and does not require the classical asymptotic theorem.

## Transfer below a height cutoff, with a chosen phase

Now allow q to range over every anchor that eventually reaches 5 and is larger than max(b,2), not a fixed-time layer. For desired first-hit parity epsilon choose j in {0,1} by
```
j = epsilon - k - t(q) - m  (mod 2),
```
where t(q) is the first-hit time of q for 1. The parity of m is already determined by 2^m q=1 mod 3, so this specifies j before choosing m. Solve
```
2^m q = 1 + 3 b 2^(-j)  (mod 3^(s+1))
```
with 2<=m<=D, and put y=2^j(2^m q-1)/3. As before y recovers j from v2(y); guessing m recovers q, so each output occurs at most D-1 times. Also n<r+(2^k/3^s)2^(D+1)q, which preserves the exponent for fixed cylinder. [Krasikov–Lagarias, Bounds using Difference Inequalities](https://arxiv.org/abs/math/0205002), applied to the precursor 5, supplies at least c·X^0.84 eligible anchors below X up to subtracting the finitely many small ones. Hence the same exponent holds in either phase in every fixed cylinder.

## Why the distinction matters

The local parity word fixes the affine prefix and the congruence for the repair; classical global counting pays for the abundance. The extension to even anchors is the difference between transferring a complete layer and transferring only a weighted odd subtree. TT degree alone cannot retain this first-hit time, since these successful seeds all have computable parity tapes. The argument does not bound the exceptions or deal with a prescribed starting value. Neither this layer transfer nor the classical bounds settles a Collatz–automorphism tower equivalence.

Exact integer replay checked 3,060 repaired routes for prefix widths 0–7 (all residues, four unit anchors per residue, time repair and both added-time parities). The algebra above is independent of this finite replay.
