# The 37 unsafe nine-gap tapes at 199 have a simple shape

The [exact quotient and inverse census](./heraclitus-gilbreath-nine-gap-terminal-quotient-bad-fibers-injective.md) gives 37 unsafe tapes in the positive nine-gap simplex of total at most 29. An independent phase-interval search recovers the same 37 after visiting 143,570 feasible interval nodes, and gives the following description in physical gap coordinates.

Three complete residual simplices, with no holes, all first fail at the fifth append:
```
first four gaps     lower bound on fifth gap    number
(1,1,1,1)                    19                   21
(2,1,1,1)                    19                    6
(4,1,1,1)                    17                    6
```
In each row the fifth through ninth gaps can be raised arbitrarily above their lower bounds (the four unmarked coordinates have lower bound 1), subject only to total at most 29. The four remaining tapes first fail at the ninth append:
```
(1,1,1,1,1,1,1,1,20)
(1,1,1,1,1,1,1,1,21)
(1,2,1,1,2,1,1,1,19)
(2,1,1,1,2,1,1,1,19)
```

For replay, take the phaseRun and simplex split of [the single-span replay](./gilbreath-eight-gap-single-span-simplex-three-prime-wheel.md), set K=9, p=199, S=29, and use the full old edge down from the true odd-prime prefix. Instead of stopping at the first unsafe singleton, collect it and continue. Compare the resulting set of distinct vectors with the three rows and four points above. Each box is bounded in the same parity class; the common total is reapplied after every split. Hence exact singleton folds remain the only source of positive failure assertions.

The census separates two different failure locations: fifth-coordinate concentration can spend two spare units along a whole Ferrers cone, while terminal concentration leaves four isolated alternatives. These are hypothetical tapes, not consecutive-prime counterexamples.
