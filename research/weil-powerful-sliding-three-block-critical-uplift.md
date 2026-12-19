# Three sliding blocks at critical total uplift: an exact boundary constant

Take three aligned disjoint (k\)-windows of consecutive sites, (k\ge2), called A, B, C. Test each aligned sitewise powerful product against (T). In the first and second gaps require every strict intermediate window to pass (c_1T^{1+a}) and (c_2T^{2-a}), respectively, with (0<a<1) and (c_1,c_2>0) fixed. At this critical total uplift the [macroscopic tableau fraction](https://github.com/eliottcassidy2000/math/blob/bf18224c8e5006e7e44c3a81ffec606b6ad13f04/research/weil-powerful-sliding-windows-total-uplift-tableau-law.md) is zero. Nevertheless the joint density is asymptotic to a strictly positive constant times (T^{-3/2}), with no logarithm. The constant is **the same for every interior split (0<a<1)**, though the four growing log shares change with the split.

## Active coordinates and surviving integer marks

The tight aligned totals are 1 in log base (T), since the feasible point below attains total 3. The shifted inequalities from the tableau force each partial sum row to be identically 0, (a), or 1, respectively. Hence the optimal face is a point with four positive coordinates: the last A site, first B site, last B site, first C site, of shares (1,a,1-a,1). All other sites stay as integer marks in the boundary limit, not as manufactured shares.

Let (P_A,P_B,P_C) be the products of the marked small parts within their aligned blocks. Let (M_1,M_2) be the smallest product of the small parts appearing in any strict intermediate window of the first and second gaps, respectively. Every first-gap window contains the last A and first B sites, and every second-gap window contains the last B and first C sites, so each collection reduces to its single most restrictive minimum (M_i).

Write (x,y,z,w) for the four active log fluctuations after subtracting their shares times (log T), and let

    u₀=−log P_A, w₀=−log P_C, b₀=−log P_B,
    d₁=log(c₁/M₁), d₂=log(c₂/M₂),
    D=b₀+u₀+w₀−d₁−d₂.
The normal constraints are (x\ge u_0, w\ge w_0, y+z\ge b_0, x+y\ge d_1, z+w\ge d_2).

## Evaluate the normal integral

Use (u=x-u_0, v=w-w_0, g=x+y-d_1, h=z+w-d_2). The Jacobian is one in absolute value; all four new variables are nonnegative, and (u+v\le g+h-D). Thus, conditioned on the small integer marks, the normal integral including the four square carrier factors (1/2) is

    exp(−(d₁+d₂)/2) · J(D),
    J(D) = (1/32) ∫₀∞ s(s−D)₊² e^(−s/2) ds
         = 3−D+D²/8                  for D≤0,
           e^(−D/2)(3+D/2)           for D≥0.
Here (s=g+h) supplies the factor (s), while the (u,v) triangle supplies ((s-D)_+^2/2). This also gives a sampler for the fluctuation: sample (s) with the indicated density, split (g,h) uniformly, and independently sample (u,v) uniformly in their triangle given (s). Then undo the coordinate change.

Apply [the forced-zero boundary theorem](https://github.com/eliottcassidy2000/math/blob/a52f7daf021ed08c1a5073bc60e128ebdf7f4e4a/research/gauss-powerful-cover-face-boundary-law-forced-zero-sites.md) with the four active sites. It gives the leading constant as the active square-removal Euler factor times the average of this explicit normal integral under the tilted law of the remaining integer marks. The compact part of the integral is unchanged by the split (a); every active site grows on every interior split and none of the marks changes roles. The same domination in the boundary theorem applies to the fixed threshold multipliers (c_1,c_2), which only translate the normal constraints. Both pieces of (J) match at (D=0). At (a=0) or 1 one interior endpoint becomes a small site, and the formula with this active set must not be used.

This is the three-block counterpart of [the two-block critical tableau crossover](https://github.com/eliottcassidy2000/math/blob/e7bde5460d5713d5efccbbc45987925e48226b5e/research/littlewood-powerful-window-critical-sliding-tableau-crossover.md). The latter's Gamma cutoff becomes a shifted triangular-volume constraint on two matched sums. Neither result is a bound for the largest individual window.
