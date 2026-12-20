# The depth-51 cutoff is already certified through prime 47

An independent exact cap-six cone enumeration reproduces [the depth-51 height-three cutoff](https://github.com/eliottcassidy2000/math/blob/961bb19c0fe2825b1c59a64fcb36b9fd3fdb0c2c/research/gauss-gilbreath-cap-six-height-three-all-cones-cutoff.md) with the wheel stopping at 47. The count at lengths 49 through 52 is 4,2,2,0. Both longest survivors are reflections of
```
512163212616323451654543233636163665436545165454323
```
This 51-gap word has half-span 191, and its 52 offsets miss at least one class at each prime through 47. It is then admissible at all primes, because every prime ≥53 exceeds the number of sites. Thus depth 51 is sharp for this fixed-cap, local-congruence model by one level: at depth 50 the witness has apex three (checked by the difference update). Consecutive-prime realization of the last surviving word is conditional on prime tuples, with standard CRT blockers for the skipped offsets; the upper bound for actual prime blocks above 47 is unconditional.

For exact replay take the linked frontier enumeration, delete 53 from P, and additionally print the length-51 frontier. It is the displayed word and its reflection, and the next frontier is empty. The linked rule never misses a high child: at least one of its two parents has height ≥3, and every contiguous restriction preserves wheel admissibility. This does not address height two or the wall starting at 2.

Repeated the full enumeration with the reduced wheels through 43 and 41: both still have an empty length-52 frontier. The unconditional conclusion therefore applies to prime blocks above 41. The exact through-47 witness census above is unchanged.

The reduced wheels through 37 and 31 also have empty length-52 frontiers. In particular every block of primes above 31 with gaps at most 12 has half-gap height at most 2 from depth 51 on. To reproduce these checks, truncate P at the indicated prime and stop the same enumeration at length 52.

The wheel through 29 also has an empty length-52 frontier, strengthening the unconditional starting-prime threshold to above 29. This is the smallest wheel endpoint tested here, not a minimality claim.
