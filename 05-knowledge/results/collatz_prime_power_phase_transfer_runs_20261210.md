# Low-run grid rigidity and the exact Collatz run minimum at a prime power

**Proved in the positive homogeneous endpoint chart, over all primitive directions.** Fix a prime \(p\), \(e\ge2\), \(m=p^e\), and \(h=p^{e-1}\). Among primitive two-color words of full slope \((X^AY^B)^m\) with coprime \(A,B>0\) and [maximum cyclotomic cancellation](collatz_optimal_cyclotomic_content_20261210.md), the least number of horizontal runs is exactly
\[
                              h+p-1.
\]
There are equally many vertical runs. **Every optimal-content word with fewer than \(2h\) runs of each color contracts to the unit direction** by dividing horizontal lengths by \(A\) and vertical lengths by \(B\). Thus the global run minimum is attained at the shortest expanded length \(2m\), but it applies to larger directions too. For \(e=1\) the minimum is one run of each color, attained by \(U^pV^p\). For example \(m=9\) needs five horizontal and five vertical runs, whereas \(m=8\) gives the same minimum by \(4+2-1=5\).

The rigidity is not just a count of physical edge packets. At equality the transfer of the horizontal run phases modulo \(p\) is supported on a tree with \(p\) vertices and \(p-1\) edges.

## 1. A low-run word is forced onto the scaled grid

Write \(D\) for any content-optimal omitted spectrum in the [direction classification](collatz_cyclotomic_minimal_directions_20261210.md). Put \(P_D\) equal to the largest prime underlying any **pure** full prime-power order in \(D\), including order 2 when present (use 2 as a default). Every nonempty horizontal or vertical packet then contains at least \(m/P_D\) edges. For a pure order \(q=p^e\), its one-cycle packet is balanced in the residues modulo \(q/p\), by the same polynomial reduction used below. Its nonzero support occupies at least a \(1/p\) fraction of its clock, and repetition to length \(m\) preserves that fraction. A twisted packet has complementary parity rows, hence support exactly \(m/2\); a nonzero parity-only packet has at least \(m/2\) support. A nonzero constant packet has \(m\).

One horizontal packet lies in a single residue class \(y\bmod B\). Each of its edges is in a distinct horizontal run: translating a point by a nonzero multiple of \((A,B)\) changes its height. Thus **each** height residue containing a horizontal run needs at least \(m/P_D\) horizontal runs. If the total \(r<2m/P_D\), all horizontal runs have one height residue modulo \(B\). Applying the vertical version gives a single \(x\bmod A\) residue for all vertical runs. Every corner is therefore in one coset of \(A\mathbb Z\times B\mathbb Z\). After translation and division of its two coordinates by \(A,B\), respectively, the word has direction \((1,1)\), exactly the same run count, and the same spectra: scaling bijects the occupied signed-corner exponent cosets and keeps the longitudinal clock in every coset unchanged. The converse dilation preserves all these properties.

For a prime power \(P_D=p\), the cutoff is \(2h\). Because \(h+p-1<2h\), it is enough to prove the exact minimum after contracting. The same packet count gives a stronger mixed-clock lower bound via residue compression below. For \(m=2q\) with \(q=p^e\) odd and \(D=\{2,2q\}\), the cutoff is \(m=2q\), so the unit-direction bound \(q+2\) from that note is the global run minimum **for the folded spectrum**. When \(p=3,e\ge2\), the alternative pure spectrum \(D=\{2,q\}\) has the lower bound \(4q/3\ge q+2\), so \(q+2\) is global across both spectra there.

### Compressing arbitrary residue footprints

Let \(s_x\) be the number of \(x\bmod A\) residues used by vertical runs and \(s_y\) the number of \(y\bmod B\) residues used by horizontal runs. Each coordinate of every signed corner belongs to one of these residues. Replace its residue by its index in the sorted occupied list and scale the quotient: for \(x=Au+\xi,\ y=Bv+\eta\) send the corner to
\[
          (s_xu+\operatorname{rank}(\xi),\ s_yv+\operatorname{rank}(\eta)),
\]
ranked from zero. This strictly preserves coordinate comparisons on the occupied sets and hence the run word geometry. Signed corners lie in the same packet exactly when both residues coincide and \(u-v\) coincides; their clock differences are differences of \(u\). These data are unchanged. Thus the compressed chart has the same \(D\), even when its direction \((s_x,s_y)\) is **not** coprime. There is no claim that it has the same literal primitivity under a nonprimitive direction. To read \(D\) in that chart, the Laurent ring is a free module over the Laurent ring in its full direction monomial, with one basis element per exponent coset. This holds even with torsion in the quotient, so polynomial divisibility is still packetwise. The endpoint relations with horizontal and vertical packets work unchanged, since \(1-X\) and \(1-Y\) are each coprime to the cyclotomic polynomial in the new direction monomial.

The horizontal and vertical capacity proof of the direction classification depends only on these packet facts, not coprimality. It gives \(s_x,s_y\ge c\). Summing the packet run charge over residues therefore yields
\[
                           r\ge c\,m/P_D
\]
for every optimal spectrum with capacity \(c\), in every direction. Moreover any putative equality word has both footprints of size \(c\) if each individual residue bound is exact. This compresses the search for an extremal run pattern to a bounded axis direction without making a finite claim about larger words generally.

**Small mixed case.** For \(m=6\), the folded spectrum gives five runs of each color. The pure spectrum \(\{2,3\}\) needs at least four, and four runs would have \(s_x=s_y=2\) by the footprint bound. Thus it would occur in the compressed \(12\)-by-\(12\) staircase with four runs of each color. The exact replay enumerates all \(\binom{11}{3}^2=27{,}225\) such words and finds no pure spectrum. In compressed coordinates the packet key is the two residues modulo 2 and \(\lfloor x/2\rfloor-\lfloor y/2\rfloor\), not just transverse height. This proves the *global* minimum over both spectra at \(m=6\) is five, using that finite exclusion.

## 2. Each level is balanced modulo the predecessor clock

In the periodic staircase, let the unit horizontal edge at coordinate \(x=k\) have height \(k+H(k)\); \(H\) has period \(m\). Monotonicity is exactly \(H(k+1)\ge H(k)-1\). The occupied values of \(H\) form an integer interval: it cannot skip a level on a downward passage around the period. A horizontal run consists of consecutive descending values of \(H\), so each level can appear at most once in a given horizontal run.

The maximum-cancellation spectrum omits only order \(m\) besides order 1. For every occupied level \(\ell\) the binary packet \(\mathbf1_{H(k)=\ell}\) therefore has the same count \(a_\ell\) in each residue modulo \(h\). Indeed reduction of its schedule polynomial modulo \(T^h-1\) has degree below \(h\) and is divisible by \((T^h-1)/(T-1)\). In particular the level appears \(ha_\ell\) times per period, each \(a_\ell\) is a positive integer, and \(\sum_\ell a_\ell=p\). If some \(a_\ell\ge2\), there are already at least \(2h>h+p-1\) runs. Otherwise there are exactly \(p\) levels, each occurring once in each residue modulo \(h\). Shift them to \(0,\ldots,p-1\).

## 3. Why \(p-1\) extra runs are necessary

For a horizontal run that starts at \(x=k\), write \(a\) for the number of omitted top levels, and \(b\) for the number of omitted bottom levels. It traverses precisely
\[
                     p-1-a,\ p-2-a,\ldots,b
\]
and has length \(p-a-b\). Read the horizontal-run phase \(z\) as its actual height modulo \(p\), and the initial socket \(t=k+p-1\bmod p\). Then
\[
                    t=z+a,\qquad t'=z-b \pmod p
\]
where \(t'\) is the initial socket of the next horizontal run, because the horizontal coordinate advances by the run's length and stays fixed on vertical steps.

For each fixed level \(\ell\), all residues \(x\bmod h\) occur once, and \(p\mid h\). Its phase \(x+\ell\bmod p\) therefore takes every value exactly \(h/p\) times. If \(r_z\) is the number of runs of phase \(z\), every level is omitted by exactly \(d_z=r_z-h/p\) of them. At the top level this says precisely \(d_z\) runs in phase \(z\) omit a positive number \(a\) of top levels. Comparing omissions at adjacent levels shows that the number of phase-\(z\) runs with \(a=j\) is exactly the number with \(b=p-j\), for each \(1\le j<p\): those are the top omissions gained and bottom omissions lost upon moving up one level.

Build a multigraph on \(\mathbb Z/p\). Each top omission \(a>0\) at phase \(z\) supplies a copy of the edge \(\{z,z+a\}\). Its matched bottom omission \(b=p-a\) uses the same edge \(\{z,z-b\}\). Over every run, the transfer \(t\to z\to t'\) therefore follows this graph (with a stationary step for zero omissions). Successive runs share the intermediate socket \(t'\), so the graph contains a single itinerary through all phases: each phase occurs since it sees \(h/p>0\) copies of every level. The graph is connected and has exactly \(\sum_z d_z=r-h\) edges counted with multiplicity. Hence \(r-h\ge p-1\). At equality exactly a tree is possible. This argument uses the matching of labelled omission counts; merely summing missing levels does not give the \(p-1\) cost.

## 4. A staircase attaining the bound

Write \(k=\lambda h+j\) with \(0\le\lambda<p\), \(0\le j<h\), and set
\[
                      H(k)=(\lambda-j)\bmod p
\]
using the representative in \([0,p-1]\). Each fixed \(j\) gives all \(p\) levels, so all proper nontrivial orders cancel. The packets are nonconstant, so order \(m\) is omitted and the word is primitive by the lcm test. Within a block of length \(h\), relative levels descend by one until the jump \(0\to p-1\), preserving geometric monotonicity. At each seam the last and next relative levels agree, giving a positive jump of one in actual height; this holds across the periodic seam too.

If each block continued with its own phase, the full collection of blocks would have \(p(h/p)=h\) vertical jumps. Replacing their seams by the actual seams leaves a positive jump at the one seam leaving relative level zero, and adds one at each of the other \(p-1\) seams. The count is \(h+p-1\) and hence the lower bound is sharp.

## Archive route and exact controls

[S197's bounded-span physical transfer](../../00-navigation/S197.md) suggested tracking the start and finish socket of a run, not just its span. [S220's finite-length binary envelopes](../../00-navigation/S220.md) suggested treating the minimum number of runs separately from a degree maximum. [S269's digit ports](../../00-navigation/S269.md) suggested reading the phase digit in two distinct ways before trying to glue the seams. The previously proved \((1,1)\) run count \(q+2\) for the distinct folded clock \(m=2q,\ q\) odd, uses complement parity instead; it does not explain the prime-power tree.

The [exact replay](../../04-computation/experiments/collatz_prime_power_phase_transfer_runs_20261210.js) enumerates 66,087 balanced level boards at clocks \(4,8,9,16,32\), checks the literal phase-transfer graph on the low-run boards, verifies 45 larger constructions, screens 43,816 run words in non-unit directions (12 primitive optimum hits, all aligned as predicted), and supplies the 27,225-word pure \(m=6\) exclusion. The all-order argument is independent of those checks. It concerns symbolic endpoint content, not a theorem about actual Collatz orbit convergence.
