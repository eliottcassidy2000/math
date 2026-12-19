# Cap-three terminal carry: a Pascal bank of maximal-height runs

The [single odd endpoint carry](https://github.com/eliottcassidy2000/abstract-structures/blob/4a276e8d1034a1201aaecac3a801d6d2d35d12fd/abstract-concepts/gilbreath-cap-three-terminal-carry-maximal-degree.md) illustrates maximal degree. Here the formula works for **every** fixed parity tape and gives a genuine consecutive-prime restriction at ordinary gap cap six.

Let D be absolute neighboring difference, and write a_j=p_j+2x_j in {0,1,2,3}, j=0,…,n−1. Let z_j=1[a_j=3p_j], equivalently 1+x_j+p_j over F₂. Every cell of the triangle has a low bit given by binary Pascal.

## Every odd cell has a one-address carry

More generally, at any cap H>0 an apex has value H iff all its inputs belong to {0,H} and their binary (divided-by-H) Pascal apex is 1. Indeed, a row of {0,H} with at least one H can only lift to a row of {0,H}: a jump of H fixes its two endpoints to 0,H, and equality or an H jump propagates this property across the entire row. Pull back repeatedly from the apex H. The converse is binary differencing followed by scaling.

In the cap-three case, an odd cell is 1 or 3. On its entire cone, 3 is therefore attained at precisely one high-bit address: x equals p there. In particular, the high bit of any odd cell is the product of the z's in that cone, regardless of how many odd marks it has. If the final parity is odd, the terminal high bit has degree n.

## If parity dies before the apex

Suppose the first all-zero parity row is at depth s, with 1≤s≤n−1. The preceding row has constant parity 1, since its binary differences vanish and it was not all zero. Its width is m+1 with m=n−s. Each high bit in that row is the product of the s consecutive z's in its light cone. From there all differences reduce to XOR of high bits: the first fold from odd entries cancels the common 1, and later entries are 0 or 2. Thus the final high bit is exactly
    XOR over j binary-submask of m of (z_j z_(j+1) … z_(j+s−1)).
There are 2^popcount(m) distinct monomials, so the degree is exactly s, and the distribution over uniform high bits depends only on n and s, not on the original low-bit tape. If s=0 the whole input was even and its high-bit transform was binary from the start.

This gives an O(ns) exact counting algorithm for the probability of height 2 in the even case: scan uniform z bits with a state recording the trailing run of ones capped at s and the parity accumulator. Flip the latter at a marked window's right end precisely when the trailing run has reached s. When the marked windows are disjoint (e.g. s≤2^v₂(m)), the probability has the closed form (1−(1−2^(1−s))^(2^popcount(m)))/2. For n=8, s=2, m=6, the four disjoint windows give 120 of 256 high-bit tapes attaining 2. Keeping only the two outer marked windows would predict 96, so the additional named Pascal marks can change the count.

## True consecutive primes: at cap six, mixed mod-four gaps cannot have apex 2

Take n≥2 consecutive ordinary prime gaps, all in {2,4,6}, with first prime >5. Use their half gaps as the input a. Then z_j=1 exactly at ordinary gaps 6, since a_j is strictly positive. No run has four such gaps: its five consecutive prime sites would visit every residue modulo 5, with one divisible by 5.

If parity first dies at depth s≥4, all the monomials vanish by that mod-five constraint. If s=2, the row just before death is all ones, so the input parity alternates and has no pair of consecutive ones. If s=3, the parity row at depth 2 is all ones, so p_(j+2)=1−p_j and there is no triple of consecutive ones. In either case there is no run of s copies of ordinary gap 6. If the terminal parity is odd, the apex cannot be 3 because an input entirely in {0,3} would have to be all 3 and yield zero at the first difference. Therefore every such tape whose half-gap parities are mixed has *integer apex equal to its binary parity*. The only exception to that parity prediction at this gap cap is a tape of ordinary gaps in {2,6}, at which s=1 and the formula selects marked gaps of size 6. The consecutive primes 23,29,31 give the short witness with apex 2. An all-even half-gap tape is all 2 and has zero apex.

Exhaustive synthetic replay checked 349,520 cap-three tapes at widths 2–9. An exact sieve scan through 5,000,000, starting above 5, covered 54,175 windows with at least two gaps and ordinary cap six. The same integer gate also held on all 5,197 endpoint paths of length at least two allowed by the 2·3·5·7·11 wheel and steps 2,4,6. The proof itself does not need those enumerations. This is for uniform cap six on a window, not for the unrestricted bulk or the wall from 2.
