# Exact defect threshold for h simultaneous complementary replacements

Extend the [single-block comparison](https://github.com/eliottcassidy2000/math/blob/d949658ca9948dd473bddd92527587cfd479d9db/research/sparse-complementary-join-positive-defect-comparison.md) to r complement-closed blocks. Install every replacement of up to h blocks from a named base union, and its complement, where 1≤h≤r. On any integral level-k cover of cost 2k+d, the missing threshold in the full Cartesian join is at most
```
(r−h) floor(d/(2h)).
```
Thus defect below 2h guarantees that the very same cover works on the full join.

Proof. Take the lighter of the base union and its complement; it weighs k+c with c≤floor(d/2). Replacing at most h blocks from this base is legal: for the complementary base these replacements are complements of replacements from the original. In each block measure the drop from its base support to its weakest local support, a nonnegative integer. The h largest drops sum to at most c, since that replacement is installed. All others are at most floor(c/h). Subtracting c from the total drop gives the claimed bound on the full deficit.

The bound is attained whenever d is a multiple of 2h, in particular at the first possible loss d=2h. Give each block four predicates with weights (a,a,0,0), and let its support family be all two-element subsets. Choose a base with one weight-a element. The total is 2ra, and the minimum installed support weight is (r−h)a, attained after h replacements. At this level k=(r−h)a the defect is d=2ha. The full join has a zero-weight support, so its deficit is exactly (r−h)a. For h=r there is of course no loss. This sharp threshold concerns a fixed cover's validity, not a lower bound on optimizing probe counts or any claim about actual Rule 30 phase decoding.
