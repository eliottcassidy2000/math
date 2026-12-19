# The exact worst-case positive separating half-gap

In [the sharp linear-scale note](https://github.com/eliottcassidy2000/math/blob/8331600fec4d7f4d6a953c087131fa23d0e4173f/research/gilbreath-first-cooling-sharp-half-gap-search.md), the universal cutoff was nH+1 and fixed-histogram examples matched its coefficient. Without the histogram restriction, the exact finite cutoff for two unequal nonnegative length-n fronts of cap H and identical coordinatewise parity is:

| cap | n=1 | n=2 | n>=3 |
|---|---:|---:|---:|
| 2 | 1 | 4 | 2n |
| 3 | 2 | 4 | 3n−1 |
| H>=4 | H−1 | 2H−2 | nH−1 |

The cutoff is the maximum, over the allowed pairs, of the least *positive* h at which their first-cooling indices differ. The definition uses old depth j and the new value after folding old depth j. It does not require the fronts to be genuine consecutive-prime fronts.

## Upper bounds

Let j be the first differing index and P their common prefix sum before j. Write u>v for the two heights there. If v>=2, select h=P+v. Earlier outputs are at least v; the smaller site cools while the larger leaves at least 2 by common parity. If v<=1, select h=P+u, or h=P+u−1 when u>=3: earlier outputs are at least 2, and only the larger site can report j. At j=0 the lower edge also works for u=2 when the other site is cold.

These give the upper bounds for n=1 and cap 2, and for cap 3 give 3(n−1)+2. At cap 3, n=2, only common prefix 3 needs care: the differing heights must be (2,0) or (3,1); h=1 leaves the common first output 2, then the larger site cools and the smaller is cold. At cap H>=4 the probes give nH−1. For n=2, the only case not already covered by 2H−2 is a common first height H and a hot-versus-cold difference with larger second height H. At h=1 the shared output is H−1>=3, and the hot second site cools.

## Sharp pairs

* n=1: use (H) versus (H mod 2). The least gap is H−1.
* Cap 2, n>=2: common prefix of n−1 copies of 2, last heights 2 and 0.
* Cap 3, n>=3: common prefix of n−1 copies of 3, last heights 2 and 0.
* Cap H>=4, n>=3: common prefix of n−1 copies of H, last heights H and H mod 2.
* n=2: use (2,2) versus (2,0) for cap 3, and (H−1,H) versus (H−1,H mod 2) for H>=4.

For a common H-prefix of length r>=2, let y be the surviving output. The last common fold cannot be on the reflected branch with output >=H−1: its incoming value would have been <=1, impossible after a survived hot common site. If there has already been a reflection, all following values lie in [0,H]; they cannot subsequently exceed H−2 after any surviving fold with input >=2. Therefore an output >=H−1 requires pure subtraction through the common prefix. This immediately gives the sharp lower bound with r=n−1 and H>=4. For H in {2,3}, a surviving common prefix likewise cannot reflect at its last fold (input >=2 would give output <=1), nor continue after an earlier reflection (the next input, if survived, is in [2,H]). Hence surviving requires pure subtraction with remainder at least 2, and h=rH+2 is the first possibility and cools the larger last site. The one-fold cap-2 prefix has the same first surviving positive input, 4, by direct check. For n=2 with first height H−1 (H>=4), the reflected output on positive h is at most H−2, so reaching H−1 first requires h=2H−2.

This is a sharper cutoff for one separating input; it is not the query count to reconstruct an unknown row. It uses the ordered boundary of [right-edge tomography](https://github.com/eliottcassidy2000/math/blob/f9b6d97c34c6ba2027c9233e1ec2628fb0086367/research/gilbreath-first-cooling-right-edge-tomography.md), the [address versus survival distinction](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/gilbreath-staircase-address-survival.md) and the [cap-three arrival distinction](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/gilbreath-cap-three-single-contact-dyadic-delay.md). Read with the [prime-probe obstruction](https://github.com/eliottcassidy2000/abstract-structures/blob/5e5a98990a79817f3c12ece8db2e74b1a1307809/abstract-concepts/gilbreath-first-cooling-prime-wheel-adjacent-pair-threshold.md): even when a separating probe is known, the primes need not supply it.

Exhaustive profile-prefix comparison independently verified all caps 2 through 6 and lengths 1 through 6. The sharpness pairs have positive first height and no neighboring zeros, so they are realizable as fronts of positive integer tapes by recursively taking neighboring sums; not asserted realizable on prime tapes.
