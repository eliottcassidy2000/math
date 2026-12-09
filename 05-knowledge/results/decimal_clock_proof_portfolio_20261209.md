# What the missing decimal block can prove: clocks, moment collisions, and a sharp runner seam

This session starts from the [998001 complement-lift law](decimal_998001_complement_lift_and_digit_cubes_20261209.md) and [modular digit-power basins](all_base_digit_powers_modular_mixing_and_basins_20261208.md), then uses a seeded sample of older repository work, not only files with “digit” in the title. The recurring move is to keep a compressed observation and add the **boundary comparison that makes it predictive**. Below are four exact returns from that search and a 24-route workbench. [Replay](../../04-computation/decimal_clock_proof_portfolio_replay_20261209.js), no dependencies.

## 1. The decimal clock and radix nine are the same lift, with a sharp 2-adic exception

Let \(B\ge3,\ D=B-1,\ 1\le c<D,\ (c,D)=1\). Long division of \(c/D^e\) in base \(B\) runs through \(R=cB^i\bmod D^e\). If \(D\) is odd **or a multiple of four**, it visits exactly the \(N=D^{e-1}\) remainders \(c\bmod D\). For odd \(p\mid D\), \(v_p(B^h-1)=v_p(D)+v_p(h)\); the identical formula holds at 2 if \(4\mid D\). These follow by raising \(1+D\) to the prime and expanding, then checking exponents coprime to that prime. Combining the required divisibilities on \(h\) proves the period and hence exhausts the residue class. The earlier local proof for even \(B\) was not the sharp hypothesis.

Over \(R/D^e=x\), the \(D\) possible lifts report
\[
q'_j=j+\left\lfloor(j+q)/D\right\rfloor,\qquad q=\lfloor Bx\rfloor,\quad 0\le j<D.
\]
They skip exactly \(D-q\), by the single threshold \(j+q=D\). In particular the **64-phase base-nine clock** \(1/512=1/8^3\) has seven appearances of each of its nine symbols, with one extra \(1\). At exponent two it reads \(0,1,2,3,4,5,6,8\). This explains the 64-clock in the [two twenty-report quotients](radix9_64_two_twenty_reports_aliquot_metagraph_20261209.md) from the same carry as the 999-clock, without identifying the quotients with digit histograms.

For the remaining case \(D=2m\), \(m\) odd, let \(k=v_2(B+1)\ge2\). At \(e\ge2\) the exact period is
\[
m^{e-1}\,2^{\max(1,e-k)}.
\]
Indeed odd powers of \(B\) give valuation 1 for \(B^h-1\); for even \(h\), \(v_2(B^h-1)=k+v_2(h)\) by squaring, since \(B^2\equiv1\bmod 8\). The even powers fill the subgroup \(1\bmod 2^{\min(e,k+1)}\), by comparing its size with the order of \(B^2\). Odd powers fill its \(B\)-translate. The odd-modulus and 2-modulus clocks have coprime periods, so the whole orbit consists of two arithmetic progressions specified by \(R\equiv c\bmod m\) and \(R\equiv c\) or \(cB\bmod 2^{\min(e,k+1)}\). Thus the exceptional case still has an exact count, but as **two shifted grids**, not one. For \(B=7\), the periods at \(e=3,4,5\) are \(18,54,324\), instead of \(36,216,1296\). Every interval discrepancy is strictly less than two counts, less than one in the single-grid case.

**Full-window carry.** Take \(A=B^L\) and \(H=(A-1)/D\); read \(L\) consecutive blocks as a single integer \(q=\lfloor Ax\rfloor\). The entire lifted window is \(Hj+\lfloor(j+q)/D\rfloor\). This is the same single threshold, but applied to an ordered word, not to its unordered moments. For any half-open interval \([u,v)\subseteq[0,1)\), one full-grid count is
\[
\lceil Nv-c/D\rceil-\lceil Nu-c/D\rceil.
\]
Sum over the disjoint runs of the queried event, not over its individual words. For real weights on ordered word bins, summation by parts bounds the count error by the total variation of the weights (the endpoint discrepancy is zero). This gives an exact boundary-budget control for an ordered window, not a cancellation estimate for primes. With all blocks visible, the optimal fixed phase horizon is the smallest \(L\) with \(B^L\ge N\): finer bins cannot contain two grid points; fewer than \(N\) bins cannot separate the phases.

## 2. Cube sums recover the 999 phases in exactly eleven readings

**Theorem.** Take digit base \(b\ge3\), block width \(w\ge2\), and \(B=b^w\). On the cyclic word \(0,1,\ldots,B-3,B-1\), report \(F(n)=\sum g(d)\) for the \(w\) digits, where \(g(0)=0\) and the increments \(g(d+1)-g(d)\) are positive and strictly increasing. The smallest guaranteed phase-identifying horizon is \(b^{w-2}+1\). This applies to every digit power of exponent at least two. For \(D\equiv2\bmod4\) this word still is the square-denominator clock with \(c=1\), since \(B^j\equiv1+jD\bmod D^2\).

For an ordinary step, let \(t\) be the number of trailing \(b-1\)'s and \(d\) the digit immediately preceding them. Put \(M=g(b-1)\). Then
\[
F(n+1)-F(n)=-tM+[g(d+1)-g(d)].
\]
The bracket is strictly between 0 and \(M\); the integer part of the quotient by \(M\) decodes \(t\), and the bracket decodes \(d\). The jump over \(B-2\) has difference \(g(b-1)-g(b-3)\), greater than the largest ordinary positive difference; the wrap is \(-wM\), distinct from all ordinary differences. Either exception identifies its phase immediately. Otherwise \(b^{w-2}\) pending increments encounter some \(t\ge w-2\). The suffix and \(d\) then leave at most one unknown digit, which the absolute \(F(n)\) determines. Propagate backwards by the known number of clock steps. Sharpness: start at \(b^{w-2}\) and \(b^{w-1}\). The leading unit occupies a different digit in each word; the lower \(w-2\) digits run together through their entire range. For \(b=10,w=3\) the starts are \(010\) and \(100\), which agree ten times and differ on the eleventh. The alias becomes an address as soon as one asks the chronological carry question.

There is a complementary extreme. Read only the bit "is this block 000?" on the 999-clock. It still has the full period, but needs **998** readings in the worst case: all starts avoiding the marker give the same word until only one unmarked start remains. At every exponent in a full grid the zero-block count is \(K=(N\pm1)/B\) for \(e\ge2\), since zero is not the exceptional block. As \((K,N)=1\), any smaller period would force a common divisor, which proves the same full-period claim. The exponent-one clock is trivial. This is a concrete separation between *faithful eventually* and *fast to decode*. Compare the [reflected tournament decoder](tournament_routed_observer_target_selective_20261209.md) and the [Ferrers carry enabled only at port 9](squaresum_ferrers_routed_zeckendorf_fork_20261209.md).

## 3. Exact moment limits for decimal bags

The chronological theorem is about ordered observations at successive times. For the **static unordered** problem let \(P(z)=\sum_{d=0}^9 a_d z^d\) be the signed difference of two digit multisets. Agreement in moments 0 through \(s-1\) is exactly divisibility by \((1-z)^s\), because derivatives at 1 give the falling-factorial basis. This is the bounded-alphabet [Prouhet–Tarry–Escott question](https://people.tamu.edu/~terdelyi/papers-online/roots15IMPAN.pdf#page=2). The size of the smallest collision per bag is half the minimal nonzero \(\ell^1\) norm: common entries can be removed. Exact thresholds:

| Highest agreed moment | 0 | 1 | 2 | 3 | 4 | 5 | 6 | 7 | 8 |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| Minimum bag size | 1 | 2 | 3 | 4 | 7 | 12 | 28 | 70 | 256 |

Through moment 9 there is no collision: a degree-at-most-nine polynomial cannot have a zero of order ten. Moment 3 first collides at e.g. \(0347/1166\); reflection does not repair it because replacing \(d\) by \(9-d\) only mixes lower moments. For moments 0–4 the first size-seven witness is \(0223777/1115668\). Four moments determine **even six-digit bags**, so the data tell when to request a fourth moment and when it cannot suffice.

**Exhaustion certificate.** Start with upper bound \(\|(1-z)^s\|_1=2^s\). Enumerate \(Q=P/(1-z)^s\) by increasing coefficient; the coefficient of \(z^j\) in \(P\) equals \(Q_j\) plus a known integer. Enumerate permitted coefficients of \(P\), with first nonzero positive up to sign. If the running positive or negative mass reaches half the current best, prune: total mass is zero and both banks must balance. Compute the forced final \(s\) coefficients exactly after \(10-s\) decisions. Every strict improvement necessarily survives these bounds and is in the finite search. The replay checks the complete table. At order 9 the result also follows directly from degree: \(P\) is an integer multiple of \((1-z)^9\). At order 8 a minimizing row is \(1,-7,20,-28,14,14,-28,20,-7,1\), from \(P=(1+z)(1-z)^8\).

## 4. An exact Lonely Runner transfer, including the zero-width case

This was the best unplanned return from the older [pointwise covering audit](../../07-reflections/covering-rigidity-via-moments-is-a-dead-end-the-covering-is-pointwise-not-moment-and-the-doubling-patch-is-k-equals-n-minus-2-opus-20260630.md), [antipodal analysis](../../07-reflections/loneliness-is-antipodally-paired.md), and [primitive-ray observer](../../07-reflections/creative-primitive-rays-observers-and-compact-augmentations-codex-20260827.md).

For any integer speed set \(V\), the times with \(\min_{v\in V}\|vt\|\ge\lambda\) are a finite union of rational closed intervals and points when \(\lambda\) is rational. Cut at the exact rational threshold crossings. Apply the window formula to components of positive length, with a separate endpoint equality test. A singleton \(a/q\) in lowest terms is seen precisely when \(q\mid D^e\) and \(aD^e/q\equiv c\bmod D\) in a full grid. This is the counterpart of the carry trigger: interval coverage is enough until the window collapses to a point. It gives a **terminating discovery search** over \(e\) if there is any strict witness. For equality-only witnesses it gives a finite decision for this radix: some \(e\) can hit the point only if \(q\) is supported on \(D\), and once all \(v_p(D^e/q)\ge v_p(D)\), the required unit condition fails permanently.

For the consecutive speeds \(1,\ldots,14\), the exact continuous maximum is \(1/15\), attained only at \(a/15\) with \((a,15)=1\): the 15 points \(0,t,\ldots,14t\bmod1\) there have all cyclic gaps at least \(1/15\) and therefore equal. On the \(1/999^e\) clock, for **every \(e\ge2\)**,
\[
\max_R\min_{1\le v\le14}\|vR/999^e\|
=\frac{1}{15}-\frac{C_e}{15\cdot999^e},
\qquad C_e=\begin{cases}8976&e\text{ even},\\5964&e\text{ odd}.\end{cases}
\]
The optimal boundary is approached from below at \(1/15\) in even exponent, and from below at \(8/15\) in odd exponent. The equality times themselves are never on this clock because of the factor 5.

Proof of the sharp correction. Let \(D=999,\ M=D^e\), and write deficit \(1-15\min_v\|vt\|=\delta\). Checking the two grid points around each reduced \(a/15\) gives a candidate with \(\delta<1/1000\) for \(e\ge3\). Any maximizer thus has 15 cyclic gaps in \([(1-\delta)/15,(1+14\delta)/15]\), so is within \(14\delta/15\) of some \(a/15\) (use that \(t\) is a sum of initial cyclic gaps; the upper error also follows from the lower bound on the remaining gaps). A nonprimitive \(a\) would give some speed \(v\le14\) with \(va=0\bmod15\), contradicting this small deficit. Near a primitive \(a\), the only active speeds are \(u\) and \(15-u\), where \(au=1\bmod15\): all other distances start at \(\ge2/15\) and change by less than \(14\cdot14/(15\cdot1000)\). The left slope of the minimum is \(u\), and the right slope is \(-(15-u)\). The only possible winners are the adjacent grid points. Put \(\ell=(aM-15)\bmod (15D)\) with least nonnegative residue. The two deficits multiplied by \(M\) are \(u\ell\) and \((15-u)(15D-\ell)\). Since \(D^{e-1}\bmod15\) alternates 9 and 6, this is only a two-row check over eight primitive ports. For \(e=2\) the replay exhausts all 999 phases. This proves an exact sampling theorem and a sharp finite correction, not general LRC(14).


### Follow-through: an infinite 14-speed family, with slack

For **every** \(j\in\{1,\ldots,14\}\) and **every integer** \(v\ge15\), the set obtained from \(\{1,\ldots,14\}\) by replacing \(j\) with \(v\) has a time at which all distances are **strictly greater than \(67/1000>1/15\)**. This is a finite-plus-infinite proof for this family, not arbitrary speeds. For \(15\le v\le49\), every one of the 490 sets has a strict witness in the very same \(1/998001\) clock: scan \(R=1+999h\), \(0\le h<999\), comparing integers \(1000\min(v_iR\bmod M,M-(v_iR\bmod M))>67M\). The replay checks every set.

For the infinite tail, the following open intervals work for all thirteen original speeds except the omitted one. Each length is greater than \(134/50000\). For a new speed \(v\ge50\) the connected closed forbidden intervals \(\|vt\|\le67/1000\) each have length \(134/(1000v)\le134/50000\); they are separated by open gaps. They therefore cannot cover the full exhibited interval. Endpoints in the table are written without reducing to emphasize their source among crossings \((1000h\pm67)/(1000v_i)\).

| Omitted speed | Strict witness interval for the other thirteen |
|---:|---|
| 1 | `(67/2000, 933/14000)` |
| 2 | `(6067/13000, 1933/4000)` |
| 3 | `(4067/13000, 1933/6000)` |
| 4 | `(2067/8000, 2933/11000)` |
| 5 | `(2067/11000, 1933/10000)` |
| 6 | `(2067/12000, 1933/11000)` |
| 7 | `(1067/8000, 1933/14000)` |
| 8 | `(1067/9000, 933/7000)` |
| 9 | `(3067/7000, 4933/11000)` |
| 10 | `(2067/7000, 3933/13000)` |
| 11 | `(1067/4000, 1933/7000)` |
| 12 | `(2067/5000, 2933/7000)` |
| 13 | `(5067/11000, 933/2000)` |
| 14 | `(67/1000, 933/13000)` |

To verify the interval ledger without decimals, subdivide at the above crossings, test a mediant in each piece, and check the interior endpoints themselves. Off the cut set no threshold can change sign. This extends single-clock experiments to a proved infinite family using the same repair idea: **keep one strict interval after the deletion, then let a length bound pay for the inserted constraint**. Positive-width witnesses for the tail are also eventually hit by higher powers of the decimal clock.


### Second follow-through: two replacements, uniformly

The same strict \(67/1000\) bound holds after replacing **any two** of \(1,\ldots,14\) by **any distinct** integers \(x,y\ge15\). This time the forbidden intervals may overlap; one maximum-width bound alone does not handle both.

Write \(a=134/1000\) for the fraction of a period forbidden by one speed. On any real interval \(I\) of length \(L\), the forbidden measure for speed \(v\) is at most \(aL+a(1-a)/v\). To see this, the periodic primitive of \(1_{\|t\|\le 67/1000}-a\) grows by exactly \(a(1-a)\) on its forbidden arc and falls by the same amount on the complementary arc. Its total oscillation bounds the correction between arbitrary endpoints; rescale by \(v\). Now combine this bound with the intersection of the thirteen or twelve old interval constraints:

* If \(x,y\ge68\), each of the 91 twelve-speed cores has a strict interval of length at least \(526000/112000000\). On it the sum of the two forbidden measures is strictly less than the interval length, by \(2aL+2a(1-a)/68<L\).
* If \(15\le x\le67<y\), every core augmented by \(x\) has a strict interval of length at least \(1377000/684000000\). It exceeds the largest connected closed forbidden interval \(134/(1000y)\) for \(y\). One more speed cannot cover it.
* If \(x,y\le67\), all **125,398** finite instances have a strict witness on the same 999-phase \(1/998001\) clock. Compute a 999-bit mask for each speed; intersect the old core mask with the two new masks. Every intersection is nonempty.

The replay computes both minimum interval widths exactly, by sorted rational crossings and mediants, and exhausts the finite masks. This is an infinite-family theorem with exact finite certificates. It does not depend on the global Lonely Runner conjecture.

## 5. Twenty-four techniques to reuse

The four worked sections are the main deliverable; the other rows give a specific test or construction, not a claim that the distant problem has been solved. The older reflections were sampled by a deterministic LCG with seed 998001 from markdown reflections of 1,450–29,999 bytes in the returned directory listing. This supplements targeted reads; it is not a whole-repo census.

| Technique / source | Concrete way to use it |
|---|---|
| 1. Missing complement, decimal lift | Predict the entire next histogram from the one omitted value at each parent, not the individual next chronological digit. Proved above in the expanded base range. |
| 2. Signed precision, [mod-19 and period 20](aliquot_mathieu_mod19_phase_and_integral_lift_20261209.md) | Separate a return visible at old precision from motion in the extension. At the radix seam this produces two explicit cosets instead of discarding the exceptional base. |
| 3. Marked clocks, [64 phases and twenty reports](radix9_64_two_twenty_reports_aliquot_metagraph_20261209.md) | Compute whole-clock histograms by one excess block; test transition prediction separately. The radix-nine count is proved above. |
| 4. Turn static readings into increments, digit cubes | Recover digit depth by the scale of the drop and the next digit by its residual; the optimal horizon is proved above. |
| 5. Sparse anchors, [adaptive source memory](adaptive_mod19_certificate_memory_20261004.md) | Ask whether a single marker proves full period via gcd, then measure its largest blind window independently; 998 vs 11 in the decimal example. |
| 6. Routed observation, [tournament probes](tournament_routed_observer_target_selective_20261209.md) | On a collided fiber, choose a fourth moment for an unordered question, or one detected carry for an ordered question. Do not silently treat these as the same problem. |
| 7. Collision police, [moment kernels](../COMPLETE_INVARIANT_CATALOG.md) | Replace endless ad hoc feature tests by a signed-measure lattice and a monotone mass bound. The decimal moment table is an executed example. |
| 8. Weighted differences, [220/820](aliquot_220_820_double_null_log_zeta_20261209.md) | Draw the annihilated test modes before borrowing a filter. On consecutive lag bins a weight step is a boundary term; on log-zeta dilations the relevant symbol is instead a Mellin polynomial. |
| 9. Pointwise coverage, [rigidity audit](../../07-reflections/covering-rigidity-via-moments-is-a-dead-end-the-covering-is-pointwise-not-moment-and-the-doubling-patch-is-k-equals-n-minus-2-opus-20260630.md) | Use ceilings on the actual good intervals and handle singleton endpoints separately. Executed for consecutive fourteen speeds. |
| 10. Antipodal pairing, [runner sign](../../07-reflections/loneliness-is-antipodally-paired.md) | Pair \(a/15,1-a/15\) but do not identify their sampled times: the coset \(c\) becomes \(D-c\). The asymmetry is the signed correction. |
| 11. Keep thin atoms, [algorithmic Collatz measure](algorithmic_collatz_measure_20261005.md) | A small discrepancy does not recover a singleton. Retain the congruence-and-height test alongside each bounded interval transfer. Implemented for exact endpoint membership here. |
| 12. Typed energy bridge, [BSG/PFR audit](../../07-reflections/bsg-pfr-attack-the-wrong-half-the-crux-is-the-diophantine-to-energy-bridge-boxeph-S104.md) | Count energy of nonempty *runs* first; a histogram alone does not imply an ordered concentration. Need a geometric implication before invoking inverse theory. |
| 13. Two-sided Latin constraints, [105 fringe](105_latin_reciprocal_fringe_20261130/README.md) | Combine observed forward blocks with inverse lifts; the lift table is an ordered inclusion and the exact missing label is its inverse witness. |
| 14. Shared carry, [Ferrers fork](squaresum_ferrers_routed_zeckendorf_fork_20261209.md) | Compare boundaries as ranks before lifting to a physical graph. The decimal trigger is \(j+q=D\), the golden one is a small interval; only the ranked switch grammar is shared. |
| 15. Expose the operator, [9–16–25 braid](9_16_25_braid_zeckendorf_ghost_cycles_euler_density_20261208.md) | Carry the amplitudes until after composition. Compare cube reports at consecutive times, not three static moments of a single time. |
| 16. Algebraic endpoint fields, [exact boundary certificates](algebraic_boundary_certificates_20261019.md) | Replace rational ceiling comparisons by certified algebraic comparisons when endpoints involve a Perron or golden parameter. Certify equality separately. |
| 17. Integral vs visible kernel, [DVR thickness](../../07-reflections/keller-derivative-gcd-hidden-thickness-boundary-codex-20260816.md) | Add valuation of the first nonzero lift to a residue certificate. Our split at \(v_2(B+1)\) supplies an explicit test case; not a planar Jacobian implication. |
| 18. Torsor before trace, [Kummer overlaps](absolute_shtuka_kummer_torsor_overlap_20261209.md) | Use the order test on overlaps before comparing projected clock lengths. The single-grid versus two-grid case is a finite precision test object, not an absolute shtuka. |
| 19. Three measures, [cube basins](digit_cube_ternary_gates_two_step_20261208/README.md) | Keep true dynamical cycles, finite word cylinders and residue classes separate. For windows along \(1/D^e\), feed attraction queries to the exact word census; don't infer independence in time. |
| 20. Border vs bulk, [Paley/Golay](../../07-reflections/border-remembers-doubling-forgets-the-gleason-ring-from-two-paley-tournaments-cbx0611s3.md) | Try higher joint multiplicities only on the classes left tied by low marginals. The decimal switch is the simple one-boundary control. |
| 21. Prototype versus automorphism, [tournament decomposition](../../07-reflections/intransitivity-is-the-relation-modulo-its-tree-klein-20261026.md) | Before folding rotations, check that the operation commutes with the fold. Distinguish equality of window counts from identification of addresses. |
| 22. Puncture then repair, [fourteen-runner feedback loop](../../07-reflections/lonely-runner-feedback-loop-s375.md) | Scan the intervals opened by one missing constraint, then insert only the failing threshold endpoints. This suggests a targeted extension of the all-grid interval count to near-consecutive speed sets. |
| 23. Signed telescoping, [type-A roots](../../07-reflections/formalization-root-signs-and-packet-modules.md) | Encode a boundary shift as a signed difference of two adjacent level certificates. Summing along chronological edges cancels interior comparisons; the wrap carries the residual. |
| 24. Structural vs numerical identity, [30,240 and Moore balance](30240_jacobian_moore_forced_balance_20261203/README.md) | Require an explicit map on states and forecasts. Multiplicative order gives one for \(1/512\) versus \(1/998001\) at the level of lift rule, not at the level of labeled tournament graphs. |

The next strongest experiment is to extend the proved two-replacement family to three replacements by stratifying small, mixed and large inserted speeds, with periodic measure for the large speeds and exact support intersections for the small ones. In parallel, compare the chronological decoder on the two shifted grids at bases \(3,7,11\), where a single carry may require a coset mark as well. The existing theorem makes both comparisons precise.
