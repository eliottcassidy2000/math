# Actual next gaps can miss inside a perturbed right-edge basin

The [complete real-prime basin census](https://github.com/eliottcassidy2000/math/blob/9d4a548cfbf10a818a4cdb055a0606a78aa871db/research/gilbreath-actual-right-edge-basin-and-parity-bound.md) found that directly continuing 29 to 37 after dropping 31 only loses the gap 0. This is the finer test: retain the whole set of even gaps rather than the radius or complete-interval flag. Even genuine prime labels with just two omissions can put the actual next gap in an internal hole while staying well below the radius.

Let an apex-1 prefix have right edge r_0,...,r_n with r_n=1. Start at the set S={0,2} of inputs to the last fold. For r from r_(n-1) down to r_1 replace S by
```
(r+S) union {r-s : s in S, s<=r}.
```
This is the exact inverse image on nonnegative even inputs. The two branches overlap only at r, and only when 0 belongs to S, so each step adds exactly |S intersect [1,r]| new inputs. In particular the full maximum **always** equals B=2+sum r_i, even if the certificate of a complete interval fails. Moreover the two modulo-four classes have maxima B and B−2, allocated according to the residue of B. Indeed for even s the two inverse branches have the same mod-four residue; in every class the translated positive branch wins the maximum. Starting with 0 and 2 proves the assertion by induction. This class-top statement does not fill the intervening residues.

## Census

Index primes starting at p_0=2. Omit one or two indices among 1,...,32, and retain the rest through p_288=1879. Begin counting after the last omitted index and restrict to prefixes that already have apex 1. A missed actual next gap is recorded only when that next prime exists inside the census.

| Omission count | Apex-1 endpoints | Complete basin | Only 0 missing below the maximum | Positive holes | Actual gap hits a hole | Actual gap above maximum |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 1 | 8,681 | 8,677 | 2 | 2 | 0 | 0 |
| 2 | 131,898 | 131,860 | 10 | 28 | 10 | 0 |

Omit only 23: at endpoint 31 the first missing positive gap is 10, but the actual gap 6 is safe. At endpoint 37 the missing gap is 26 and the actual gap 4 is safe. Omit both 23 and 41: at endpoint 43 the whole set is {2,6,10,14,18,20,22}; the gap 4 to the genuine next prime 47 misses, despite a radius of 22. Omit 47 and 53: at endpoint 71 the gap 2 to 73 is already missing from a basin of radius 44. Omit 59 and 67: at endpoint 71 the basin is {4,6,8,10,12,14,16}, excluding the gap 2. These reclassify some delayed failures in the [earlier apex census](https://github.com/eliottcassidy2000/math/blob/8415f2cc1e41d28c958f9720bb4cdde2fb071960/research/gilbreath-two-prime-omissions-actual-suffix-census.md); the new observable is the full preimage and the distinction between an interior hole and an out-of-radius gap.

Replay: sieve p_0,...,p_288. For each omitted index set update the right edge in place by emitting the incoming value and carrying the absolute difference from the old slot. Skip omitted indices, prefixes before or at the last omission, and prefixes with apex not 1. The complete-interval test takes one reverse scan; only use exact set inversion above when that scan fails. Count a positive hole only below B, and compare the actual next gap to both S and B. None of this shows a hole on an unaltered genuine-prime prefix or proves an asymptotic bound.
