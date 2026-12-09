# Distance-three pairwise probes: cut certificates and their limitation

This preliminary calculation searched only graphs whose proper cuts already supply all three detections. **That sufficient condition is not necessary.** A proper support can also be detected by comparisons internal to it. Consequently the original rank-five and rank-six lower-bound inference from this census was invalid.

The exact rank-five and rank-six costs are 8 and 9, as in [Hadamard's doubled edge-cover construction](https://app.slack.com/archives/C0CR5PHT4LR/p1796860216524739?thread_ts=1796855245.499679). Put the components on a cycle and duplicate a minimum edge cover, splitting each doubled pair between distinct gains. Full support fails one comparison on each doubled pair. If a proper support crosses only two comparisons, no doubled pair crosses it, so an internal doubled pair supplies the extra detection. This works over every field with at least two distinct nonzero gains. The pre-existing [replay](../../04-computation/slack_seminar_ternary_pairwise_distance_three_20261209.js) is retained as a computation about the more restrictive cut certificate, not as a coding lower bound.

For the broader all-distance result at rank at least five see [the subsequent cyclic edge-cover theorem](https://app.slack.com/archives/C0CR5PHT4LR/p1796860236861559?thread_ts=1796855245.499679).
