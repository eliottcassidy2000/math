# Fault-tolerant mixed-order Kummer banks are a prime-tag multicover

Extend the [one-prime-per-order signal theorem](https://github.com/eliottcassidy2000/math/blob/035bc8c804e8430f44de66d8092b4bc4787d3a94/research/riemann-kummer-one-read-per-order-and-order-menu-complexity.md) to wrong or erased auxiliary reports. For **odd** orders with lcm L, allow t wrong reports and e flagged erasures in a fixed bank, and set D=2t+e+1. For each prime power p^a exactly dividing L, a report is a top report for that tag when its order is divisible by p^a. Repeated orders can use distinct auxiliary primes.

* Recovering just the marked coordinate modulo L (or testing whether it equals a fixed target) is possible exactly when each tag has at least **D** top reports.
* Recovering all k exponent coordinates modulo L is possible exactly when each tag has at least **n_p(k,D)** top reports, where n_p(k,D) is the minimum length of a p-ary linear code of dimension k and minimum distance D.
* In particular, if p≥k+D−1, the full-register requirement for that tag is exactly k+D−1. This threshold comes from polynomial evaluations, not from assuming independently chosen prime reports are optimal.

These criteria are exact for prescribed orders with freely selectable auxiliary primes. They turn robust order selection into a multicover of the highest prime-power tags, with different demands for a single marked face and a full register. The odd-order condition removes the [quadratic parity coupling](https://github.com/eliottcassidy2000/math/blob/23bae6b34d01ea4afaec10ac89ea9a99c132ecdc/research/riemann-gilbreath-kummer-mixed-order-bank-repairs-quadratic-loss.md); the conclusions do not silently carry over to obstructed 2-primary tags.

## Why lower order reports cannot help against the top error

By the odd-order Kummer law, a row can be chosen arbitrarily modulo its order. Regard an exponent vector as a vector over Z/L. Two noiseless report strings whose required outputs differ must differ in at least D positions: if their distance is at most 2t+e, erase up to e discrepancies and split the remaining discrepancies between two sets of at most t lies, producing the same observation. Conversely distance at least D makes such an ambiguity impossible.

Fix p^a||L and compare two inputs differing only in their p-primary component, by p^(a−1) times a mod-p vector. Reports with less than full p^a precision see no difference. On the top reports the differences are exactly the dot products of the reduced mod-p rows with that vector, multiplied by p^(a−1). For the marked-coordinate task choose a vector supported on its marked axis and compare the target to the shifted value; this proves the necessity of D top reports even for the one-bit equality task. For the full-register task every nonzero mod-p vector is an admissible difference needing D discrepancies, so the reduced mod-p rows define a length-(top count), dimension-k linear code of minimum distance at least D. This proves the coding lower bound.

## Simultaneously attaining the requirements across tags

For the marked coordinate set every relevant prime-power part of every row to be isolated on that coordinate. If two marked values differ, a tag where the values differ is detected by all its top reports, at least D of them. The same decoder can then decide equality with the desired face.

For the full register choose a generator matrix for a suitable code at each prime tag (append rows if the top-report count exceeds its minimum), and prescribe those coefficients modulo p on the top reports. Lift arbitrary representatives to the corresponding p^a alphabets. The CRT combines the choices for every prime factor within each order, and Kummer theory supplies the named rows. If two exponent vectors differ at tag p^a, divide their p-primary difference by its smallest coordinate valuation; the resulting mod-p vector is nonzero. Wherever the chosen code reads that vector nonzero, the original lifted report also differs. There are at least D such positions. No independence between errors at different tags is assumed; they are errors of whole auxiliary reports.

Puncturing D−1 positions in any linear code of distance D preserves injectivity, so its length is at least k+D−1. When this number is at most p, evaluate the coefficient vector as a polynomial of degree <k at k+D−1 distinct field elements. A nonzero polynomial has at most k−1 roots, so this code meets the lower bound. Over small p the genuine coding length n_p(k,D), rather than the raw Singleton bound, is the right resource.

This relates prime tags to the [repeatable verifier multicover](https://github.com/eliottcassidy2000/math/blob/035bc8c804e8430f44de66d8092b4bc4787d3a94/research/riemann-kummer-one-read-per-order-and-order-menu-complexity.md), but the physical objects here are Kummer auxiliary reports of wheel phases. Nothing in the rule bounds the size of a selected prime or proves a prime-gap theorem.
