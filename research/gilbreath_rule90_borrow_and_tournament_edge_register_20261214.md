# Rule 90 with borrow marks, and a tournament edge register

Start from the atlas's [odd-phase colors](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/gilbreath-disjoint-triangles-odd-phase-colors.md) and [saturated sibling distance](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/cross-fold-seams/gilbreath-saturated-sibling-distance.md). Those are certificate colors read from an integer array. The question here is which colors can themselves evolve, and whether the same addresses have an exact tournament readout. Compare the parity/tower setting in [Chase–Hunter–Tao](https://arxiv.org/html/2607.08712v1) and the actual Hamilton-path target in [Chan–Pak, §6.5](https://www.math.ucla.edu/~pak/papers/DominoPermanent16.pdf#page=17).

## 1. Parity is the only nontrivial proper quotient of absolute difference

Let S be all nonnegative integers, or the capped interval {0,...,M}. Say a labeling is autonomous at one cell if the label of |a-b| is a function of the two parent labels for all a,b in S. Its equal-label relation is a congruence.

If there is any collision a~b with a<b, then 0~b-a (pair both with a). Let m be the least positive integer equivalent to zero. For every m<=x in S, pairing 0~m with x gives x~x-m. Thus any integer is equivalent to its residue modulo m. Also a~b implies 0~|a-b|, and reduction followed by minimality shows m divides a-b. The relation is exactly congruence modulo m. If m>=3, pairing 0~m with 1 gives 1~m-1, contradicting m dividing m-2. Thus m=1 (constant) or m=2 (parity). If there is no collision the labeling is injective.

In particular, even with a known finite height cap, a one-cell autonomous palette that distinguishes more than parity must retain *every* possible height. This does not rule out neighborhood states, marked edges, or labels specialized to the consecutive-prime subshift. Also there is no continuous extension of real/nonnegative-integer absolute difference from integer inputs to Z_2^2: (1,2^j) tends 2-adically to (1,0), but its outputs tend to -1 rather than 1. The obstruction is the ordering, not subtraction.

## 2. Each higher binary plane satisfies a forced Rule 90

Write B_k(a)=floor(a/2^k) mod 2 and r_k(a)=a mod 2^k. Define an edge mark E_k(a,b)=1 exactly when the larger parent has the smaller residue r_k, otherwise 0. Then
```
B_k(|a-b|) = B_k(a) XOR B_k(b) XOR E_k(a,b).
```
Subtract the smaller parent from the larger, splitting each into quotient and residue. Exactly one borrow is required if the signed residue difference is negative; mod 2 the quotient subtraction and any borrow are XOR. At k=0 the mark is zero. At k=1 it marks exactly a mixed-parity pair whose larger parent is even. Giving the comparison is sufficient for the borrow; at equal residues no comparison is needed. Fixing a comparison field makes the corresponding signed subtractions continuous over both the reals and Z_2, but choosing a field compatible with the integer orbit still requires order information.

In the one-sided moving coordinates of the difference triangle let L=I+S over F_2 (S shifts one site to the left). For depth d,
```
B_k(d) = L^d B_k(0) XOR [ XOR_{j=0}^{d-1} L^(d-1-j) E_k(j) ].
```
Here E_k(j) is the row of borrow marks produced by parents on row j. At depth 2^q, L^(2^q)=I+S^(2^q), so the homogeneous term reads only the two ends. The possible forcing sites in its dependency cone number sum_{i<2^q}2^popcount(i)=3^q, the same recursively repeated three-way Pascal support. This is a count of marked positions, not an independence claim.

For half-gaps g_i=(p_(i+1)-p_i)/2 of odd primes, let v_i=(p_i-1)/2 mod 2. Then g mod 2=L v; at gap depth 2^q-1 its parity comes from just v_i XOR v_(i+2^q). Even identical top mod-4 words do not specify the next bit at a dyadic apex:
- Consecutive primes (41,43,47,53,59,61) give half-gaps (1,2,3,3,1), exact depth-four apex 0.
- Consecutive primes (311,313,317,331,337,347) give (1,2,7,3,5), exact apex 2.
- A second pair at depth eight is (601,607,613,617,619,631,641,643,647,653) versus (1847,1861,1867,1871,1873,1877,1879,1889,1901,1907), with apices 0 and 2 and a common top word mod 4.

These are interior windows, not failures of the wall from prime 3. A bound below 4 together with the second-bit vanishing would establish a binary wall on the bounded segment; the Rule 90 quotient alone provides neither.

## 3. One arc flip reads an entire binary tape as a difference of Hamilton counts

Take a transitive core in order, and one apex z. Contact b_i=1 means core vertex i points into z. In a Hamilton path visiting z, the core lists before and after z must each be increasing. For a path in which the last index before z exceeds the first after z, write these indices j>i. This requires (b_i,b_j)=(0,1), and the j-i-1 vertices strictly between them are free. Otherwise the before/after sets are consecutive pieces; including empty ones, their number is the number of 10 transitions after padding the contact word by 1 on the left and 0 on the right. This is 1 plus the number of internal 01 transitions. Therefore
```
H(b) = 1 + sum_{i<j} w_(j-i) (1-b_i)b_j,
w_1=2, w_d=2^(d-1) for d>=2.
```
Now write a word x of n digits, most significant first, in the first n contacts as b_i=1-x_i. Put one guard contact 1 between the word and the final contact e. Compare the two tournaments by flipping only e from 0 to 1. Its guard contributes zero; its remaining distances run from 2 to n+1. Thus
```
(H(e=1) - H(e=0))/2 = integer value of x.
```
Without the intervening guard, the two nearest data positions have identical weight, so this terminal-flip readout is not injective when n>=2. Prepending successively more significant digits gives nested pairs of induced subtournaments, with an identical marked arc at every size. Reduction of the normalized difference modulo 2^k then reads exactly the k innermost digits. This is the precise inverse-limit connection between marked tournament pairs and binary tapes. It is not a literal shtuka construction: no algebro-geometric Frobenius or modification data have been supplied.

The same register can read either a prime-gap parity word or the selected borrow marks of one dyadic block. This places both in the same Hamilton-path observable. It proves all even numbers occur as a *difference* across one arc flip. It does not prove that all the proposed individual odd values occur. In fact the base H(e=0) within this guarded family is 1 only for the all-zero encoded word: any 0 contact among the data makes a positive term with the later 1 guard. The count baseline must be controlled by a different construction to advance the individual-value conjecture.

## Replay

Regenerate consecutive primes by a sieve through 1907, check the listed windows and take successive adjacent absolute differences. Independently, a subset-by-last-vertex Hamilton path DP checked the contrast for all 1,023 words of length 0 through 9. Exhaustive a,b in [0,255], k=1,...,9 checked 589,824 borrow identities. The proofs are independent of these finite checks.

## Next test

Couple the comparison marks to the atlas's integer slope/size bounds to force even borrow parity *at the moving edge*, rather than assuming the interior marks are typical. On the tournament side look for a marked family in which the baseline can be prescribed independently of at least a low-order segment of the register, then check exact integer coverage rather than residue surjectivity.
