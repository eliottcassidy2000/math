# Sharp signed Collatz collars for moving one internal halving seam

This extends [the many-parent collar](https://github.com/eliottcassidy2000/math/commit/3403b2c907df9adb402bc4d35289f6e10d1f45de) and [marked affine diamonds](https://github.com/eliottcassidy2000/math/commit/9a3c3f0b4785ad8627c305ba6dce8a405ce411fd). Instead of changing the length of a one-edge predecessor, fix the terminal odd y, the number r of odd steps, the total halving budget, and every cumulative halving mark except the one at an internal seam i (1≤i<r). Moving that seam exchanges halvings between steps i and i+1 while preserving their sum.

Use the signed rail 3x+sigma, sigma=±1. Write P for the fixed cumulative halving count before step i, and a for that step's variable count. Then all admissible seam values a lie in one residue class modulo

    tau_i = ord_(3^(i+1))(2) = 2·3^i.

For fixed target and fixed other data, impose positivity and require the starting predecessor itself to have a predecessor (3 does not divide it). The admissible values, before the endpoint truncation from the two positive exponents and positive start, omit exactly one of every three slots in that progression. In particular for t eligible starts from the same marked context,

    x_max - x_min ≥ 2^i (2^(tau_i floor(3(t-1)/2)) - 1)/3^(i+1),

and the lower bound is attained for each i,t on either rail with suitable context and target. For two eligible starts at i=1,2 the sharp gaps are 14 and 38,836; at i=4 the gap exceeds 3^69. Thus for the initial-band widths of [all 447 Banthia candidates](https://github.com/eliottcassidy2000/math/commit/9673692c1b680ae1bc8c866469b97e7b798bfd25) a named target and context have *at most one* eligible start in that band when the moving seam is at index i≥4. This is an exclusion for a family of rival joins, not an exclusion of a candidate period.

## The seam congruence

Let A_j be cumulative halvings through step j, with A_0=0 and A_r=H. Iteration reads

    3^r x(a) = 2^H y - sigma sum_(j=0)^(r-1) 3^(r-1-j) 2^A_j.

Only A_i=P+a changes, so for two seam choices

    x(a')-x(a) = -sigma 2^P (2^a'-2^a)/3^(i+1).

Once one residue works, integrality of the start holds for exactly the congruence class mod tau_i by the displayed difference. The order formula follows from order two mod 3 and LTE applied to 4^n-1. For a given positive exponent word, integrality at the start is sufficient to reconstruct the integral odd path: reduce the numerator mod 3 to show the last predecessor exists, strip off that step, and repeat. For large enough positive y all intermediates are positive; at a fixed target positive-start truncation does not weaken the lower bound. At each backward step an odd integer predecessor, as given by the formula, realizes the exact valuation because the successor is odd.

Increasing a by tau_i changes x modulo 3 by the same nonzero residue at every slot, since v_3(2^tau_i-1)=i and the powers 2^a agree mod 3 along the slots. Thus starting sites that can themselves be lifted to a predecessor occupy two slots out of three; their adjacent seam increments alternate tau_i and 2 tau_i. The minimum span of t eligible slots is tau_i floor(3(t-1)/2). Together with P≥i−1 and a≥1 this proves the collar. Reversing sigma reverses the order in a, but not the absolute width.

For sharpness choose the first i−1 exponents all one, the first seam value a=1, and enough combined budget in the varied pair for the required span. Choose odd y in the residue class prescribed modulo 3^r by that word. Varying it further modulo 3^(r+1) chooses the omitted eligibility slot at will; take the pattern whose surviving run starts at the shorter increment, and take y large enough for positivity for the finitely many selected starts. This attains every bound. A simultaneous variation of two different seams can cancel the two numerator changes, so the result does not assert a collar after forgetting which single mark is allowed to vary.

The structural jump from 4 to 64 to 2^18 is the ternary inverse-ray odometer read deeper in its **cumulative** word. This explains why keeping one named seam fixed can preserve a tight exclusion through many appended returns, whereas a residue test on unmarked siblings cannot.
