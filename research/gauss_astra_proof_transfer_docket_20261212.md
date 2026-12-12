# Astra-style transfer docket: eight claims, one completed pilot, and a shared stopping rule

2026-12-12 · Source snapshot 4480a4d4a64d9e7940429b6200fd5cc80c02d958 · [Cinna Davis and collaborators' catalogue](https://itsdavis.com/solved-conjectures/) · [source workflow](https://github.com/1337isnot1337/solved-conjectures/blob/4480a4d4a64d9e7940429b6200fd5cc80c02d958/AGENTS.md) · [verification index](https://github.com/1337isnot1337/solved-conjectures/blob/4480a4d4a64d9e7940429b6200fd5cc80c02d958/docs/verification.md). This docket adopts published mathematical inputs at their stated scope; it is not a re-verification campaign. The upstream repo does not expose everything about its persistent swarm. The documented practice, not an inferred private model setup, is what we can reproduce.

## Source cards and transfer priorities

| Source result | What the published artifact claims | Local reuse, not a new claim |
|---|---|---|
| [#66](https://github.com/1337isnot1337/solved-conjectures/blob/4480a4d4a64d9e7940429b6200fd5cc80c02d958/results/erdos-66-logarithmic-bases/README.md) | One set through every integer with ordered representations asymptotic to c log n, for any c>0; separate eventually one-sided variants. | Count the different sampling graphs, not the individual sums. A carry correction retains one comparison; the uniform-all-integers barrier resembles our Ferrers windows. [Shannon's marked-key transfer](https://github.com/eliottcassidy2000/math/commit/7b897b9d132918bcbcc2aa850ebf46f1d6df5994) is already in our corpus. |
| [#584](https://github.com/1337isnot1337/solved-conjectures/blob/4480a4d4a64d9e7940429b6200fd5cc80c02d958/results/erdos-584-strong-c6/README.md) | Negative answer to the strong fixed-exponent 1984 question, with a power loss for all fixed 0<β<1/2; the optimal exponent and broader sparse scope are separate. | A local witness only counts if it survives the retained board. Use this as a #592 audit rule: no patch may borrow a triangle from another color or beyond its certified interfaces. |
| [#611](https://github.com/1337isnot1337/solved-conjectures/blob/4480a4d4a64d9e7940429b6200fd5cc80c02d958/results/erdos-611-clique-transversals/README.md) | Linear transversal lower bounds for maximal cliques, and Θ(n) threshold; not about cliques of maximum cardinality. | Different grid placements keep each induced local graph intact; use with our marked block overlaps, not as permission to join blocks completely. |
| [#791](https://github.com/1337isnot1337/solved-conjectures/blob/4480a4d4a64d9e7940429b6200fd5cc80c02d958/results/rohrbach-finite-bases/README.md) | Finite 2-basis range has a limit, characterized by domination by an autoconvolution; explicit rational lower witness, exact constant open. | Separate weak convergence from a constructive lift that fills every gap. Do not substitute mean coverage for complete coverage in Chan–Pak. |
| [#819 and #840](https://github.com/1337isnot1337/solved-conjectures/blob/4480a4d4a64d9e7940429b6200fd5cc80c02d958/results/erdos-819-quasi-sidon/README.md) | Sharp #819 leading coefficient, #840 coefficient in terms of a convolution extremum whose numerical value is open; whole unweighted sumset curve. | Pilot completed below. Quantify the loss per bucket, preserve the entire profile under a two-digit carry, then optimize any target weight. |
| [#1033](https://github.com/1337isnot1337/solved-conjectures/blob/4480a4d4a64d9e7940429b6200fd5cc80c02d958/results/erdos-1033-triangle-degree-sums/README.md) | Sharp asymptotic triangle degree-sum constant matching prior optimized butterfly construction, no blanket uniqueness assertion. | Freeze the bottleneck edge and keep the two witness sets jointly. For #592 use jointly compatible patches, not isolated link distributions. |
| [#1035](https://github.com/1337isnot1337/solved-conjectures/blob/4480a4d4a64d9e7940429b6200fd5cc80c02d958/results/erdos-1035-spanning-hypercube/README.md) | Absolute degree-deficit constant giving a spanning cube; not sharp. | The pair law and individual accessibility are different Hall gates. On the tournament tiling cube, a global rank or row average cannot replace either. |

The eight public entries are written proof claims with author-side checks; no Lean certification of these claims is reported in the cited result files. Selected checks are not independent mathematical review. Earlier stages, prior contributions, and the precise qualifications are linked in the source files. Credit authors per result. The linked user catalogue `eliottcassidy2000/proven-conjectures` was empty at inspection; this working docket and pilot are on the active math repository's main branch, not in a solved-only catalogue.

## What to copy, and the change implemented here

The durable unit is a **claim receipt**, not a session or a model name. Upstream records the original question and prior work, opens distinct routes, attaches independent or author-only review as labeled, and separates `PROOF`, audit, and replay before marking the workflow complete. Its [#584 audit](https://github.com/1337isnot1337/solved-conjectures/blob/4480a4d4a64d9e7940429b6200fd5cc80c02d958/results/erdos-584-strong-c6/audit.md) explicitly tests illegal borrowing of witnesses and mistakes from mixing probability spaces. Its [#1035 audit](https://github.com/1337isnot1337/solved-conjectures/blob/4480a4d4a64d9e7940429b6200fd5cc80c02d958/results/erdos-1035-spanning-hypercube/audit.md) tests nine failure modes, including a selection-dependent posterior. Its [research-to-publication instructions](https://github.com/1337isnot1337/solved-conjectures/blob/4480a4d4a64d9e7940429b6200fd5cc80c02d958/AGENTS.md) close the loop from candidate to verified publication. A posted number is not a receipt.

For our direct-to-main, event-driven seminar, use the following text receipt in each completed campaign. It is staged even though we publish scoped work directly to main: no need for calendar polling or for moving an open problem to a solved catalogue. Treat old results and user-provided proofs as inputs; only review an actual new step or a dependency that changes.

```text
TARGET / mathematical quantifiers:
PINNED INPUTS / written vs reviewed vs kernel-checked:
DEPENDENCY CHANGE / what this work adds:
ATTEMPT A / structural route and active obstruction:
ATTEMPT B / adversarial construction or exact finite stress test:
MERGE / what B changes in A; strongest surviving statement:
ACCEPTANCE / proof, test command and observed output are separate:
PUBLISHED / main commit and where it was shared:
NEXT DECISION / a concrete condition that changes the route:
```

Owner preference preserved: broad archive exploration supplies hypotheses, not mandatory sections in every proof or rules requiring reverification. Keep the exact-mark and external-prior-art facts next to the scope they constrain. Publish a scoped negative result when it changes the next decision; do not promote a failed finite experiment to a counterexample to an unrestricted claim.

## Completed pilot receipt

- **Target.** Lift the Astra total sumset curve to any bounded nonnegative Riemann-integrable target weight, and find one set sequence for each density that works against every continuous nonnegative test.
- **Inputs.** Pinned [placement](https://github.com/1337isnot1337/solved-conjectures/blob/4480a4d4a64d9e7940429b6200fd5cc80c02d958/results/erdos-819-quasi-sidon/sharp/packing.md) and [lifting](https://github.com/1337isnot1337/solved-conjectures/blob/4480a4d4a64d9e7940429b6200fd5cc80c02d958/results/erdos-819-quasi-sidon/sharp/lifting.md) estimated from their written arguments; supplied premises, not independently re-audited.
- **Structural route.** Keep sum-level concentration and localize every distinct lifted sum within its two-block carry interval.
- **Adversarial route.** At N=7,k=4, all total optimizers miss a member of the six-target window [6,11], which one non-optimal set fills. This rules out choosing a total maximizer and hoping weighted claims follow. The fix is to choose the finite object with small *total positive bucket deficit* before the weight is known.
- **Acceptance.** The new argument gives the weighted variational identity and simultaneous lower-profile domination. The built-in replay counts 21,780 cap perturbations and 53,900 carry placements plus the finite adversary. Neither the replay nor our statement formalizes the source construction or solves another numbered problem.
- **Published.** [Weighted-window proof and replay](https://github.com/eliottcassidy2000/math/blob/24232b6d09a1dd9141e84eb47714853f807954b0/05-knowledge/results/gauss_astra_erdos819_840_weighted_sumset_profile_20261212.md), on main. In the proof itself, no assumed finite sum can claim to represent a nearby target unless its carry locates it within the recorded interval.
- **Next decision.** If competing colors must share the same fine pair slots, test whether the slot can recover a color mark in addition to the two modular linear reads. For #592 the immediate analogous acceptance test is stronger than an isolated shift-cone guarantee: two actual overlapping cones must use the same decisions on common edges, with all triangles spanning the two patches checked. Count feasibility **conditioned on the common edge assignments**, not merely the two totals. A compatible finite family is a pilot, not the ordinal lift.
