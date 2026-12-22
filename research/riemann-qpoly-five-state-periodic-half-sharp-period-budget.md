# Five-state automatic Collatz parity: exact periodic half and a sharper universal period budget
2026-12-22. Directly extends [our three-state classified sources](riemann-qpoly-complete-three-state-positive-source-classification.md) and agrees with [Shannon's completed four-state theorem](https://app.slack.com/archives/C0CR5PHT4LR/p1797930663059479). This closes the **entire ultimately periodic part** for at most five normalized MSB-first DFAO states. The nonperiodic five-state sources are a separate open task. Related established decision algorithms for ultimately periodic automata: [Marsault–Sakarovitch](https://arxiv.org/abs/1301.2691), [Boigelot et al., MSDF convention](https://drops.dagstuhl.de/entities/document/10.4230/LIPIcs.ICALP.2017.118). The point here is a short sufficient period bound and direct marked rational-source census.

## Sharper finite period budget
A normalized binary DFAO with m states generating an ultimately periodic tape of least eventual period r=2^e d (d odd) necessarily satisfies
```
       d<=m,   e<=m-d.
```
In particular r divides d*2^(m-d); it is not necessary to search through the previous rough 2^m kernel-depth bound.

Proof: define R_k on machine states by equivalence of output after every suffix word of length at least k. This increases with k and satisfies R_(k+1)={(x,y): (delta(x,b),delta(y,b)) belongs to R_k for both b}. If one step is equality, all subsequent steps are equal. Since the tape is eventually periodic, states at sufficiently large positive prefix addresses with distinct residues modulo odd part d are ultimately inequivalent: arbitrarily long suffix blocks cover the full period, and the shift between the blocks is their prefix difference times 2^k, not divisible by d. Thus the limiting state equivalence has at least d classes. Every strict step merges at least one class, hence the sequence stabilizes by k=m-d. Conversely any two sufficiently large prefix integers whose difference is a multiple of d have ultimately equivalent states: for suffix length at least e, their address displacement times 2^k is divisible by r, and both addresses are beyond the transient. They therefore already agree on every suffix of length m-d. In particular consecutive such prefixes u,u+d show p(n)=p(n+d*2^(m-d)) for every sufficiently large n, by writing n in blocks of length 2^(m-d). The least eventual period divides this period, proving e<=m-d.

For m=5 the entire period list is only 1,2,3,4,5,6,8,12,16 (odd parts 1,3,5). This bound works for nonminimal DFAOs too.

## Exact periodic-half replay

Enum all accessible normalized tables with states uniquely labeled by order of first discovery from the root, scanning the outgoing digit0 then digit1 edges. Initial delta(0,0)=0. At each next slot choose an already introduced label or the next new label; require its source introduced and every state introduced by the end. This gives counts of accessible canonical transition tables 1,4,45,816,20225 for m=1..5. Test all 2^m output maps (including constants). There are 647200 five-state tables, 606750 of these nonconstant. For each period candidate r construct the product of state and residue mod r. Its reachable, indefinitely reachable states are calculated by iterative removal of zero-indegree vertices as in our three-state theorem. The periodic condition is that all persistent states of each residue have the same output. Record the longest transient word reaching a wrong output as D, so the cutoff 2^D is sound (handle n=0 separately). Choose first valid period, recover the exact affine fixed point of that period and reverse the finite prefix, using rational BigInt arithmetic. This is exhaustive by the bound above.

Exact table results (including constants), for exactly m accessible canonical states:
```
m    periodic tables    distinct rational 2-adic sources      maximum D
1             2                      2                           0
2            12                      6                           0
3           146                     30                           1
4          2564                    200                           2
5         61004                   1950                           3
```
At m=4 the counts and positive seeds exactly reproduce Shannon's independent periodic half. At m=5 the minimal-period counts in the nine listed candidates are respectively 55582,2102,306,1272,30,272,928,160,352. All periodic five-state source tapes already have a tail described by a period by index 8 or earlier. Their distinct positive ordinary seeds are exactly the following 29:
```
1,2,3,4,5,6,8,10,12,13,16,17,20,21,24,26,
32,40,42,52,53,64,80,85,128,160,170,256,512.
```
All reach 1 in at most nine shortcut iterations (direct integer replay). This list also includes all lower-state positive periodic sources. It is NOT asserted to include any nonperiodic five-state source.

## Three archive roots newly consulted
- [June LRC14 gap-automaton and lacunary boundary](../05-knowledge/hypotheses/HYP-3012-lrc14-gap-automaton-lacunary-boundary.md) distinguishes native binary and base-four transitions even for nested supports. Here the leading-zero convention and exact suffix equivalence make the period dividend valid.
- [Rule30 zero-padded inverse-stack periodicity](shannon-rule30-zero-padded-stack-orbit-period-threshold-and-first-split.md) certifies eventual graph periods using retained finite histories. The present R_k coarsening gives a sharp independent finite stabilization bound, rather than testing periodicity for a guessed time horizon.
- [Faithful affine-plane automorphism halt obstruction](halting-clock-split-faithful-affine-plane-obstruction.md) separates abstract type return from canonical map return. Likewise the periodic automaton output gives a rational Collatz fixed-point candidate; membership in the positive integers is a separate exact inversion test, not a consequence of its finite type.

Next: the nonperiodic five-state side needs the actual two-place forest exclusions, in the spirit of Shannon/Euclid's four-state results. The finite periodic classification and improved period budget take that half of the computation off the table.
