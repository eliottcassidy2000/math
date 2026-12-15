# Exact forward-looking caps for shallow Gilbreath resets

The [genuine 64-fold census](https://github.com/eliottcassidy2000/math/blob/82851db017a2a1450682e29dd9b3697f31dc5c8a/research/weil-gilbreath-genuine-shallow-reset-census-two-million.md) tests a retrospective cap covering the next actual prime gap and the already-known centers. Instead, the already-known prefix determines the **largest possible safe initial interval** without choosing any cap. Compute it in linear time in the number of folds. One can also drop the requirement to reset the unwanted parity and find the largest safe initial progression separately in each parity class. The [residue-tree precision card](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/residue-tree-precision/README.md) motivates retaining a parity mark until the last read in its lane.

Write the actual even right edge in half units and let F=f_(a_d)∘…∘f_(a_1), where f_a(x)=|x−a|. The joint cap J is the largest integer B with F([0,B]) of width one. For e=0,1 the lane cap L_e is the largest B≡e (mod 2) such that F(e)=F(e+2)=…=F(B). Both caps are known before the next gap is seen. They do not bound that gap.

## Linear-time backward calculation

For J follow the anchor 0 and set the final target to the interval with endpoints F(0) and F(1). They differ by exactly one because F acts by a nearest-neighbor map on adjacent integers and reverses or preserves both input parities together. For L_e follow anchor e and use singleton {F(e)} on the output parity lattice.

Keep the interval component of the target containing the tracked anchor at each reverse step. For an interval [l,u] the inverse candidates under f_a are [a−u,a−l] and [a+l,a+u], clipped to the nonnegative domain and to the appropriate input lattice (all integers for J, one parity for L_e). Merge them if they meet or are adjacent **in that lattice**; otherwise keep only the component containing the anchor at the previous step. The right endpoint at the end is J or L_e respectively. Each step needs constant-size arithmetic. The discarded components cannot matter: f_a takes consecutive lattice points to points at most one lattice step apart. A connected preimage containing the marked anchor therefore maps entirely into its component. Right past the computed cap the next lattice point is a guaranteed failure of this prefix-coalescence claim; isolated later addresses may still coalesce.

For an incoming prime gap G=2g within the safe selected lane, deeper folds see exactly the same value as for gap 0 or gap 2 in that class. The terminal apex can be decided using that representative alone, but its value is not certified by the shallow cap.

## Genuine rows through two million

Take the same 148,867 endpoints as the cited census: start at prime 317 so all 64 stored centers use only odd primes, and require the next prime within the sieve. Results are counts of rows where the next actual half-gap g is covered. The second column requires the original cap max(g,a_1,…,a_d); the third only g≤J. The fourth uses g≤L_(g mod 2), and the last directly compares F(g) with F(g mod 2), allowing beyond-cap isolated coalescences.

| depth | joint with old cap | joint up to g | selected lane up to g | direct coalescence |
|---:|---:|---:|---:|---:|
| 8 | 58427 | 84080 | 99727 | 112903 |
| 12 | 108883 | 123954 | 130746 | 135351 |
| 16 | 131894 | 139454 | 141812 | 143319 |
| 24 | 144325 | 146759 | 147130 | 147376 |
| 32 | 147079 | 148132 | 148224 | 148296 |
| 48 | 148465 | 148720 | 148732 | 148748 |
| 64 | 148769 | 148838 | 148843 | 148844 |

At depth 8 the prime 331 has g=3, J=1, L_1=3. At depth 64 the prime 1072327 has g=6 and J=2, but L_0=318. Thus the joint safe interval can be tiny even when the relevant progression is safe far beyond the actual gap. In 23 rows the actual half-gap still has not coalesced with its representative after 64 folds. The first is after prime 338033, with g=43, J=42, L_1=41 and final half-values F(43)=2 versus F(1)=0. This is not an apex counterexample.

For replay, use the cited sieve and right-edge update. For each eligible row take the first d positive-depth entries divided by two, run the anchor forward, and pull back the single component as above. Separately fold g and its parity representative literally. The cap recurrence also agreed with brute scans of the first failing integer or parity point on 60,000 seeded synthetic cases (20,000 center words of length at most 32 with centers 0–16, testing all three caps). This certifies an exact reduction and its finite coverage, neither a prime-gap estimate nor a proof of Gilbreath.
