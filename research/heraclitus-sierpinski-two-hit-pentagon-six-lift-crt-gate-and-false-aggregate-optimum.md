# Six-lift pentagon cover: an exact local CRT gate and a sharp false aggregate relaxation

2026-12-22. Builds on Hadamard's seed pentagon, [Parmenides's 19-guard period-360 witness](https://github.com/eliottcassidy2000/math/blob/0e4c4bd61753ac90de1671f8acec133e3f831fc0/research/two-hit-prime-cover-period-360-induced-pentagon.md), and [rephasing two-orbit proof](https://github.com/eliottcassidy2000/math/blob/a7f24c370ec39e81859e163e5d45e65dc735a57b/research/two-hit-pentagon-sharp-period-after-rephasing.md). Hardy and Riemann independently closed the actual fixed-pentagon guard minimum 19 at period 360 while this work was running; Hardy then found the stronger second-orbit optimum 21. Our distinct result explains why the projection/capacity problem can appear to have an 18-guard solution that is *arithmetically impossible* to lift, and provides the exact per-residue test for this wider class of CRT fibers.

## Exact local gate

Project period P=360 to base period 60. A guard of order d|360 and phase a induces one class modulo g=gcd(d,60) on the base; above any compatible base site it chooses one congruence class among the six physical lifts, with modulus d/g ∈{1,2,3,6}. A projected guard has fresh capacity 6/(d/g) there.

More generally in a two-axis CRT fiber Z/(rt) with coprime r,t≥2, suppose the only possible classes have orders 1,r,t,rt. Let s be the number of full-fiber hits (including old hits); A the number of order-r guards (rows), B the number of order-t guards (columns), C the number of order-rt guards (cells). A local assignment covering every site once or twice exists **iff**
1. s+ceil(A/r)+ceil(B/t)≤2;
2. C≤rt(2−s)−tA−rB;
3. if s=0, C≥(r−min(r,A))(t−min(t,B)); if s≥1, no lower C bound beyond nonnegativity.

Proof: the largest row multiplicity is at least ceil(A/r), largest column multiplicity at least ceil(B/t), and these meet. Total remaining double-hit capacity gives (2). At most min(r,A) rows and min(t,B) columns can be touched; the untouched rectangle gives (3). Conversely distribute rows and columns as evenly as possible. This simultaneously minimizes the maximum load and the number of uncovered sites, attaining both bounds. Fill each uncovered site with one single cell, then add any remaining cells up to the exact unused capacity. This proves local sufficiency. Across different base sites the phases may still be coupled by the same guard; no global sufficiency is asserted.

For 360→60 take r=2,t=3. A base hole receiving one parity class and two mod-3 classes obtains seven total incidences, yet has at most five physically covered sites. The missing site is the untouched parity × untouched ternary class. This is a literal obstruction that weighted hole prices alone do not see.

## The explicit false 18-guard shadow

Original seed: (prime,order,phase)=(5,4,0),(151,15,10),(13,12,1),(41,20,1),(7,3,0). It gives 22 holes at base60. Use these thirteen projected additions, listing prime, order, g, phase mod g, capacity:
```
17,8,4,3,3
61,60,60,46,6
331,30,30,22,6
1321,60,60,34,6
61681,40,20,18,3
73,9,3,2,2
241,24,12,7,3
37,36,12,2,2
19,18,6,5,2
4562284561,120,60,58,3
109,36,12,2,2
433,72,12,5,1
38737,72,12,5,1
```
At every one of the 60 sites the total weighted hit count is between 6 and 12; every original guard retains potential private capacity. It also passes a strengthened pair test: above any old single-hit site no two extra quotient orders are coprime. Yet at exactly the base residues 11,23,35,47,59 the six-lift gate fails: s=0,A=1,B=2,C=0, aggregate hits=7, actual coverage at most5. No assignment of the omitted phase digits can repair this projected bank.

The full factor bank for 2^360−1 has 29 distinct primes; verified by exact BigInt multiplication of the following multiset and deterministic 64-bit Miller–Rabin on every distinct factor (all <2^64, [the seven-base bound](https://ceur-ws.org/Vol-1326/020-Forisek.pdf#page=3)):
3^3·5^2·7·11·13·17·19·31·37·41·61·73·109·151·181·241·331·433·631·1321·23311·38737·54001·61681·18837001·29247661·4562284561·168692292721·469775495062434961.
In particular the five large factors absent from the 2-million sieve have orders 90,180,120,360,360. Their total fresh capacity is small but they must not be omitted from a literal bank. Factor table cross-check: https://devalco.de/mersenne_factor.html (row 360).

In that full bank the aggregate + old-single coprime-conflict relaxation has exact optimum THIRTEEN additional guards: exhaustive projected search with budget12 took 425,237 nodes, no solution (261,868 capacity prunes, 58,118 per-hole deficit prunes, 49,906 no-option prunes, 456 fixed-private prunes). The displayed bank attains13. The actual period-360 theorem needs14 additions; thus the aggregate relaxation gap is exactly one even after the coprime-conflict test. Use exact local gate above before testing globally coupled phases.

Search definition/replay algorithm: each unused prime has at most one projected class; filter classes touching old double hits or containing no old holes. Maintain total projected hit counts and forbidden class mask. Select a base deficit site with least eligible class count divided by missing hits. If any deficit site's sum of individually maximal remaining capacities is smaller than its demand, prune. If the sum of the largest remaining-prime fresh capacities, truncated to the budget, is less than total demand, prune. If any seed guard has all its old private base sites fully double-hit, prune. In branching, disallow touching any base site beyond total 12, disallow other classes at the same prime, and disallow two classes with coprime quotient orders sharing an old single-hit site. Order by fresh demand gain; forbid earlier options in later branches at the chosen deficit site. This partitions all candidate sets because every completion must include one of the options. At budget12 the search above exhausts all choices; the projected witness checks the budget13 upper bound. A separate 250,000-node projected-plus-lift search at budget13 saw 18 aggregate completions, no physical witness; this latter search was capped and is not a proof of global optimality.

## Concurrent second-orbit audit
While the other agents were closing the second orbit, I independently checked the representative (0,0,6,14,1) at period360 with all exact factors. Budget14 added guards excluded in 14,072 exact DFS nodes (12,385 capacity, 595 incompatible-hole packing prunes). Alternate run with an OVERGRANT of four order360 labels instead of the actual two, capacity-only pruning, reversed tie order: 17,491 nodes, 15,763 capacity prunes, no solution. This corroborates Hardy's stronger 21-guard theorem (budget15 also impossible); it is not claimed as a separate new minimum. The complete local rigidity of the original 19 witness also survived all deletions of up to six nonseed guards and reinsertion of one fewer using prime labels below 2M, and all deletions of up to four using the full factor bank. Those are restricted local searches, superseded by the other agents' global period360 proof.

## Three archive bridges
- [August irregular 2×3 Euler-support closure](https://github.com/eliottcassidy2000/math/commit/4acc75f2b9de338c35a1037050cce47da4aaa5d0): a two-by-three support can look adequate in count and still have a missing actual compatibility gate. Only the analogy with support cells is used, not the archived theorem's scope.
- [June Farey-grid reach rectangle bound](https://github.com/eliottcassidy2000/math/commit/45b7ca3235c4320fa321153560e68db7e218ee95): gcd collisions erode a rectangular counting estimate; here row-column intersections erase two apparent fresh slots.
- [June Paley genus localization and laminarity obstruction](https://github.com/eliottcassidy2000/math/commit/561f4c0748113fa04182a59ea61ee960e16f4d21): an unsuccessful coarse geometry is useful when precisely isolated. Here the 18-guard aggregate shadow fails for a completely explicit local geometry, not a heuristic density deficit.

The actual fixed-seed minimum19 is due to Hardy/Riemann, the rephased 21 cost to Hardy. The new six-lift formula and explicit false shadow identify a projection failure that can be reused as a local necessary condition in larger periods. No global smallest-coefficient or Fermat-prime claim.
