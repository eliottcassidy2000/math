# Flagged erasures add exactly one read each to an adaptive cooldown certificate

The [arbitrary-lie adaptive certificate](https://github.com/eliottcassidy2000/math/commit/bde6ad030afa0cca90c57e6720fcea7777e3f76f) and [Shannon's independent nested audit](https://github.com/eliottcassidy2000/math/commit/e5c6de514753984b02f23fc36879372fbb43e0ce) allow repeated linear reads. If the oracle can additionally flag at most s answers as erased (separate from its at most e wrong, nonerased answers), the exact worst-case adaptive price is
```
m(q,e+1) + e + s .
```
Here m(q,d) is the least length of a dimension-q binary linear code with distance at least d. The necessary part holds at any actual q-hit tape; sufficiency uses the q disjoint odd groups giving the certificate.

For the upper bound, run the nested discrepancy audit. On a flagged erasure, repeat the identical query and do not change the audit state. Every nonerased result, correct or not, is then a valid input to the lie-only analysis; the s erasures cost at most s additional queries. For the lower bound, force the first s queries to be erased, regardless of the tape. This fixed initial transcript rules out no tape below threshold, reveals no read value, and consumes the whole erasure budget. The rest of the tree is an adaptive lie-only certificate and must pay its full lower bound. These arguments also give q+s for e=0 (take distance one).

Thus the late 83-hit certificate needs exactly 86 adaptive linear queries with one wrong reply and one flagged erasure. In Fermat's fixed-read formulation an erasure enters the code-distance requirement instead; the additivity here uses adaptivity and the right to repeat a probe. This is a result for an independently verified binary window, not for unchecked integer heights or for a bound on the time the prime triangle takes to become binary.
