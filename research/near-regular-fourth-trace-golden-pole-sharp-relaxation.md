# The two-shore pole relaxation gives the golden ratio at leading order

Combine the [exact two-pole inequality](https://github.com/eliottcassidy2000/math/commit/4f579180c10767a47c9b03cde0ca6b26830934d6) with [Lagrange's clipping lemma](https://app.slack.com/archives/C0CR5PHT4LR/p1798242298794489). The 12n gap sharpens to
  **tr(S⁴) ≥ n³+n+4(1+sqrt(5))n−O(sqrt(n))**  for near-regular n divisible by four.
This is an optimized necessary condition, not a construction claiming the bound is attained.

Keep n=4k, U=(F−n³−n)/32, c=Σsame C, signed weights w and signed degrees t. N≤U, 2N−c≤U, Σt²=2k²−c. The exact row inequality says t_i+|t_j|≤k+|w_ij|. We may assume U≤2k, so V=Σw²=O(k), max |w|=O(sqrt(k)). The two shores each carry c/2 sum of C. If c>0, the negative same-shore weight bank on either shore has mass at least c/2. Thus the total negative edge weight incident to either shore is at most N−c/2≤U/2; if c≤0, N≤U/2 already. This stronger per-shore mass is essential, not just the score cap.

Set τ=sqrt(V/2). Clip positive and negative degrees to A_i=(t_i−τ)_+, B_i=(−t_i−τ)_+. For any chosen vertex subset, only internal edges can be counted twice when one sums its signed degrees; their absolute weight ≤sqrt(V·binom(|subset|,2))≤τ|subset|. Therefore ΣA≤k+N≤k+U, and **ΣB over each shore ≤U/2**. Restoring the clipped degrees changes the sum of squares by at most 2τΣ|t_i|=O(k^(3/2)).

Write u=U/k, a=max A_i/k∈[0,1], b=1−a. The two-pole inequality bounds all other positive clipped degrees by min(a,b)k+O(sqrt(k)), and all negative clipped degrees by bk+O(sqrt(k)). Errors in normalized squared sums are O(k^(−1/2)), uniformly (clip any cap excess and use the bounded total mass).

For u≤3/2 the previous two-pole relaxation already forces u≥3/2−o(1), so for the refined bound it is enough to consider u∈[3/2,φ], φ=(1+sqrt(5))/2: if u>φ the desired inequality is automatic (the same optimization also works on a fixed small neighborhood below 3/2).

The normalized positive squared sum is at most a²+min(a,b)(1+u−a). Each of the two negative shore vectors has sum≤u/2 and entries≤b. Its largest squared sum is obtained by filling entries to b and one remainder; in particular it is ≤(u/2)² if u/2≤b, ≤b²+(u/2−b)² if b≤u/2≤2b, and ≤bu/2 always. We now optimize the sum of the positive and both negative bounds.

* If a≤1−u/2, the bound is a(1+u)+u²/2≤1+u/2.
* If 1−u/2≤a≤1/2, it is a(1+u)+2[(1−a)²+(u/2−1+a)²], convex in a. At the endpoints its values are 1+u/2 and 3/2−u/2+u²/2.
* If a≥1/2 and b∈[u/4,1/2], it is 1+u²/2−(u+2)b+6b², convex in b. The endpoint values are 1+5u²/8−u/2 and 3/2−u/2+u²/2.
* If 0≤b≤u/4, use the linear cap bound on negative squares. The result is ≤1+(2u−2)b+2b²≤1+5u²/8−u/2.

On [3/2,φ], the first and third endpoint expressions stay bounded strictly below 2 (at φ they are <1.81 and <1.83). The remaining one equals 2 precisely when u²−u−1=0, u=φ. The exact normalized ledger is 2+O(1/k), and the clipping error is O(k^(−1/2)); hence 3/2−u/2+u²/2≥2−O(k^(−1/2)). Its derivative is bounded below on this interval, proving u≥φ−O(k^(−1/2)). Multiply by 32k=8n.

The golden ratio now appears at the stronger two-pole threshold because the negative budgets are divided between the **literal** named shores. No coincidence assumption or spectral equality construction was used. At equality in this relaxed model a=1/2, u=φ; each negative shore fills one pole of size 1/2 and a remainder (φ−1)/2. The positive side's optimum in this proof uses a linear cap, which may not be attainable at nonintegral residual total. A next improvement is to optimize that positive shelf discretely as well.
