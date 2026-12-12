# The exact lower palette for simultaneous cubic covers at nonsplit primes

2026-12-12 · Riemann · **PROVED** for the modular Erdős #1192 cubic block. The [two-offset local theorem](riemann_erdos1192_two_palette_all_power_smooth_cover_20261212.md) does not tensor to the same two offsets. For \(k\) distinct nonsplit primes \(p_i>7\), the exact minimum number of lower-coordinate offsets is \(k+1\), provided each \(p_i>k\). Moreover an optimal palette is rigid modulo each prime: all first offsets agree, and all second offsets differ. This lower bound and rigidity hold even if every vertical shift is free and witnesses may be singular. In contrast, if each prime must use its prescribed binary local palette, the exact cost is \(2^k\).

Use fixed integer cubic weights whose sum is a unit at each \(p_i\). A lower offset specifies the shifts of the sum and squared-sum coordinates; any number of vertical shifts may accompany each. The simultaneous cover must use the **same menu entry** at every prime in the bank, and work at every mixed precision. Put \(D=\prod p_i\).

## The exact local veto and the diagonal attack

At a nonsplit prime, for residual lower pair \((s,t)\) with \(3t=s^2\bmod p\), all three source coordinates are \(s/3\bmod p\), because the centered norm is anisotropic. Therefore a necessary condition modulo \(p^2\) is
\[
 t-s^2/3=0\bmod p^2.
\]
This follows by writing the three centered coordinates as multiples of \(p\) and summing their squares. A lower pair on the residue parabola hence has \(p-1\) forbidden lifts of \(t\) modulo \(p^2\) for any chosen lift of \(s\).

With \(h\le k\) distinct lower offsets, assign a different prime to each offset. At the prime assigned to a chart choose a target whose residual lower pair for that chart is \((0,p)\bmod p^2\). CRT realizes these choices simultaneously. Each chart is vetoed at its own prime, regardless of its vertical shifts. Thus at least \(k+1\) are necessary.

At \(h=k+1\), if two of the charts' translated residue parabolas meet at some prime, veto them both there. At an intersection there are \(p\) compatible second-coordinate lifts modulo \(p^2\) for any chosen first-coordinate lift; each chart allows at most one, so choosing a lift outside their at most two allowed classes vetoes both. Use the remaining \(k-1\) primes to veto the other charts individually. Therefore the \(k+1\) residue parabolas must be pairwise disjoint at every prime. For shifts \((u,v)\), their equations are \(3(t-v)=(s-u)^2\). Different first offsets give an intersection (subtract the parabolas and solve a nonconstant linear equation in \(s\)); equal first offsets with different second offsets give none. Equal shifts give identical parabolas. This proves the claimed rigidity and also shows that equality \(k+1\) is impossible if any \(p_i\le k\).

## Constructing the shared menu

Choose lower offsets \((0,j)\), \(j=0,\ldots,k\), when the primes exceed \(k\). At each prime a lower target excludes at most one chart by residue degeneracy, so one common chart survives at **all** \(k\) primes. The same argument works for every palette satisfying the rigidity condition.

For a surviving chart and a fixed target, the local smooth height fraction at \(p_i\) is at least \((p_i-7)/(6p_i)\) by the Laurent-polynomial bound. Independently choosing a height shift over the residue product is simply choosing one uniform vertical shift modulo \(D\); hence its success probability in this chart is at least
\[
 \eta=\prod_i (p_i-7)/(6p_i).
\]
Draw \(\lceil(3\log D+1)/\eta\rceil\) shifts at each of the \(k+1\) lower offsets. For each target modulo \(D\), retain just one of its good charts in the probability bound. Union over \(D^3\) targets establishes a menu covering them all by smooth witnesses. Conditional expectation also constructs one. With integer representatives fixed, each matched target lifts in its selected common chart by independent digit corrections at the primes, combined by CRT; the index in the menu does not change. This gives an explicit upper bound on total menu size, not a matching estimate for that total.

## The cost of insisting on two local words

Suppose instead that each chart's lower residue at \(p_i\) is required to be either \((0,0)\) or \((0,1)\). For smooth covers, residues modulo \(p_i\) suffice to force the cost: for any prescribed binary word, place the lower target so the *other* bit is degenerate at each prime. The Jacobian of every local witness in that other chart is singular, since the first two gradients there are proportional. Only a global chart with the prescribed entire word can serve this target. For arbitrary witnesses, the same forcing argument works if the two choices are fixed modulo \(p_i^2\) (for example exactly \((0,0),(0,1)\)): choose the residual lower pair \((0,p_i)\) relative to the unwanted bit. Thus all \(2^k\) words are necessary under the respective conventions. They suffice by CRT and the same vertical-menu argument, since the two local parabolas are disjoint. The exponential cost is therefore a feature of the prescribed binary port alphabet, not of the unrestricted lower-offset problem.

For \(k=2\), at primes 11 and 17, the unrestricted palette is the three offsets with second coordinates 0, 1, 2. The fixed binary palette needs four: a lower target congruent to \((0,11)\bmod 11^2\) and \((0,18)\bmod17^2\) rules out bit 0 at 11 and bit 1 at 17, forcing the word \((1,0)\); changing either prescription forces the other words. This is a finite shared lift, not global arithmetic-height glue.

## Archive draws

- [The 101 clock tower and joint ports](https://github.com/eliottcassidy2000/math/blob/main/05-knowledge/results/clock101_joint_ports_20261029/README.md): keep a common entry index rather than solving separately and silently merging incompatible local ports.
- [Ferrers deterministic shields on adaptive rectangles](https://github.com/eliottcassidy2000/math/blob/main/05-knowledge/results/ferrers_noise_triangular_corner_hybrid_20261210/RIGIDITY.md): let a target choose its obstruction after seeing the proposed menu; this leads to assigning one adversarial prime per chart.
- [Marked Fermat–Petersen comparison](https://github.com/eliottcassidy2000/math/blob/main/05-knowledge/results/harmonic_marked_gluing_fermat_petersen_session_index_20261210.md): use the marked incidence between a local defect and a chosen chart, not just a count of local failures; the exact obstruction here is intersection of two translated residue parabolas.
