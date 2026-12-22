# Accepting-state clipping for bounded-cooling Collatz joins

This refines the [linear per-run cutoff](https://github.com/eliottcassidy2000/math/commit/eee3f0874eb36639f02ef6eb19c3e5d6b178e0b5) by retaining only states on an accepting comparison. No linear total length claim is made.

## Trimmed accepting idle thresholds

Take the reachable automaton of the cited note and reverse-propagate from every state with remaining label counts r=s=0; its c is the already settled signed displacement. For comparing arbitrary words without fixing a remaining suffix, this is the correct acceptance superstate: reaching it means both words have consumed all zeros without a failed ternary division. Ignore edges that leave it. The states both reachable and coaccessible exhaust all accepting comparisons. On this trimmed graph, the maximum number of consecutive nonidle steps in an input-empty segment is computed by the same acyclic longest path recurrence, now forbidding targets outside the trim. When exact prefix or suffix marks are imposed, restrict acceptance or reachability further. Displacement filtering can similarly select only the desired terminal values.

For e=1..13 the trimmed threshold (longest nonidle plus one) is
```
1,1,1,2,3,7,10,12,15,17,19,24,28.
```
The improvement at 2,3,4 shows why reachable states alone overstate the actual obligation. At e=13 there are 79,160 reachable states and 62,936 trimmed states. These are exact thresholds for this accepted empty-slot language, still not necessarily the best cap for preserving all displacements of a given source: a long nonidle receipt might have a different idle witness with the same output. Also, this language does not enforce the strict multiplier ballot condition; use the earlier ballot bound as an independent sufficient cutoff when retaining that predicate.

Archive connections: complementary witness clocks motivate forward/backward trimming; the Zeckendorf guard bank distinguishes a live prefix from a full accepted address; and the marked signed table keeps the displacement on the accepting side rather than counting every accessible arithmetic state.
