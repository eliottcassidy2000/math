# An exact double-tent response to an unread center

The [integer-only cooling example](https://github.com/eliottcassidy2000/math/blob/1d28e01b368f1ccbff8b697a44753615cd33a0e1/research/heraclitus-gilbreath-depth-six-integer-only-center-cooling.md) suggests retaining the rational response of the center, not just its Lipschitz bound. There is a clean depth-six family with an exact two-interval response.

Suppose the first folded row of a seven-entry tape is

    (a,b,x,x,b+h,a+h),   h=|a−b|>0,   x≥0.

The two central first-row entries agree whenever the raw center z has equal neighbors c (then x=|z−c|). The final apex is zero except for the **two open tents** x∈(b−h,b) and x∈(b+h,b+2h), intersected with x≥0. In the first tent it is 2 min(x−(b−h),b−x); in the second it is 2 min(x−(b+h),b+2h−x). This includes degeneracy of the first tent when b<h.

Proof: the next row is (h,A,0,B,h), with A=|x−b|, B=|x−b−h|. After two more folds the row is (φ(A),|A−B|,φ(B)), where φ(v)=||h−v|−v|. On x≤b, B=A+h and φ(B)=|A−B|=h. Two remaining folds give h−φ(A), so the tent occurs precisely when 0<A<h. Likewise x≥b+h swaps A and B. In the middle A+B=h, so φ(A)=φ(B) and the apex is zero by symmetry.

If the parameters are integers and h=1, both tents have consecutive integer endpoints. **Every integer center cools even when some real centers do not.** If h=2, only the two tent midpoints are hot on the integers. Knowing the center parity can therefore certify exact zero with no upper bound on that gap.

## Two genuine prime windows

- Consecutive primes 359,367,373,379,383,389,397,401 have half-gaps (4,3,3,2,3,4,2). The first row with an unread center is (1,0,x,x,1,2), x=|z−3|. Here h=1: every nonnegative integer center gives zero, while z=9/2 gives apex 1 (x=3/2).
- Consecutive primes 124147,124153,124171,124181,124183,124193,124199,124213, read in reverse, give (7,3,5,1,5,9,3). The first row is (4,2,x,x,4,6), x=|z−5|. Here h=2 and the only hot integer x values are 1 and 5. Thus **any odd nonnegative replacement** of the actual center 1 gives zero, however large it is. The wrong-parity replacement z=4 gives 2.

These are local certificates for a named center gap. The alternate completions are not claimed to be prime windows, and the construction does not give infinite renewal.
