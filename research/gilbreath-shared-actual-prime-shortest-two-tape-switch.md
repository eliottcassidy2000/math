# An actual shared-prime adjacency switch, in all three first carry chambers

The [shared-prime almost-prime construction](https://github.com/eliottcassidy2000/math/commit/27ecdbb3679f81ea5f09a53d21a6f904e8767474) places one actual prime in two roles at the same seed, with the other labels only almost-prime. The [certified-omission construction](https://github.com/eliottcassidy2000/math/blob/18220302bb3994e6c1f7c712d278a51d6bb291d4/research/gilbreath-adjacency-composite-guards-all-carry-chambers.md) separates a growing sieve from actual adjacency. In the following finite construction all five marks are actual primes, no dilation is used, and the template is shortest in its explicitly stated class.

Consider the translated three-site tapes (x,x+a,x+a+b) and (x+a,x+2a,x+2a+b), for even a>b>0. They have identical raw gap words (a,b), so their subsequent difference rows, signed comparisons and ties agree. The point x+a+b is an endpoint on the first and an interior omission on the second. Require that the only primes in the enclosing interval are the five named sites. For a=6, b=4 and x≡1 mod 30, all omitted offsets are composite as soon as x>5: odd offsets give even sites, 2,8,14 give multiples of 3, and 4 gives a multiple of 5. The five named offsets are 0,6,10,12,16.

| x | Complete consecutive list in the enclosing interval | First carry mark |
| ---: | --- | ---: |
| 31 | 31,37,41,43,47 | 0 |
| 5641 | 5641,5647,5651,5653,5657 | +1 |
| 80671 | 80671,80677,80681,80683,80687 | −1 |

Trial division verifies each marked value. With α=(sqrt(5)−1)/2 the common start's first carry is floor(α(2x+1))−2 floor(α(x+1)), computed exactly by integer square roots. The first tape in each row is consecutive, and the second skips exactly one prime, the first tape's last mark. Thus adjacency can change while the size and all signed comparisons of the local gap word stay fixed, and the phenomenon exists in all three first carry chambers without assigning actual prime status probabilistically.

**Sharp span in this translated-template class.** Below span 16, the only choices with even a>b>0 are (4,2) and (6,2). The former fills all residues mod 3, so a prime list would need x=3 (the case x=2 is impossible for positive even gaps); its marked 9 is composite. The latter fills all residues mod 5, so a prime list requires the marked 5. The only possibility is x=5, but then the first tape skips 7 in its first gap. Therefore 16 is the minimum span in this class. This is not a minimum over every way to arrange two arbitrary tapes, not an infinite all-prime result, and not a counterexample to Gilbreath at the prime-2 wall.
