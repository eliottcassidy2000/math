# A phase-transfer tree gives the exact Collatz run minimum at a prime power

**Proved in the positive homogeneous endpoint chart, at shortest direction.** Fix a prime \(p\), \(e\ge2\), \(m=p^e\), and \(h=p^{e-1}\). Among primitive two-color words of full slope \((XY)^m\) with [maximum cyclotomic cancellation](collatz_optimal_cyclotomic_content_20261210.md), the least number of horizontal runs is exactly
\[
                              h+p-1.
\]
There are equally many vertical runs. These are the words at the shortest expanded length \(2m\) from the [direction classification](collatz_cyclotomic_minimal_directions_20261210.md); this is not a minimum over larger directions. For \(e=1\) the minimum is one run of each color, attained by \(U^pV^p\). For example \(m=9\) needs five horizontal and five vertical runs, whereas \(m=8\) needs five of each for the different reason \(4+2-1=5\).

The rigidity is not just a count of physical edge packets. At equality the transfer of the horizontal run phases modulo \(p\) is supported on a tree with \(p\) vertices and \(p-1\) edges.

## 1. Each level is balanced modulo the predecessor clock

In the periodic staircase, let the unit horizontal edge at coordinate \(x=k\) have height \(k+H(k)\); \(H\) has period \(m\). Monotonicity is exactly \(H(k+1)\ge H(k)-1\). The occupied values of \(H\) form an integer interval: it cannot skip a level on a downward passage around the period. A horizontal run consists of consecutive descending values of \(H\), so each level can appear at most once in a given horizontal run.

The maximum-cancellation spectrum omits only order \(m\) besides order 1. For every occupied level \(\ell\) the binary packet \(\mathbf1_{H(k)=\ell}\) therefore has the same count \(a_\ell\) in each residue modulo \(h\). Indeed reduction of its schedule polynomial modulo \(T^h-1\) has degree below \(h\) and is divisible by \((T^h-1)/(T-1)\). In particular the level appears \(ha_\ell\) times per period, each \(a_\ell\) is a positive integer, and \(\sum_\ell a_\ell=p\). If some \(a_\ell\ge2\), there are already at least \(2h>h+p-1\) runs. Otherwise there are exactly \(p\) levels, each occurring once in each residue modulo \(h\). Shift them to \(0,\ldots,p-1\).

## 2. Why \(p-1\) extra runs are necessary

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

## 3. A staircase attaining the bound

Write \(k=\lambda h+j\) with \(0\le\lambda<p\), \(0\le j<h\), and set
\[
                      H(k)=(\lambda-j)\bmod p
\]
using the representative in \([0,p-1]\). Each fixed \(j\) gives all \(p\) levels, so all proper nontrivial orders cancel. The packets are nonconstant, so order \(m\) is omitted and the word is primitive by the lcm test. Within a block of length \(h\), relative levels descend by one until the jump \(0\to p-1\), preserving geometric monotonicity. At each seam the last and next relative levels agree, giving a positive jump of one in actual height; this holds across the periodic seam too.

If each block continued with its own phase, the full collection of blocks would have \(p(h/p)=h\) vertical jumps. Replacing their seams by the actual seams leaves a positive jump at the one seam leaving relative level zero, and adds one at each of the other \(p-1\) seams. The count is \(h+p-1\) and hence the lower bound is sharp.

## Archive route and exact controls

[S197's bounded-span physical transfer](../../00-navigation/S197.md) suggested tracking the start and finish socket of a run, not just its span. [S220's finite-length binary envelopes](../../00-navigation/S220.md) suggested treating the minimum number of runs separately from a degree maximum. [S269's digit ports](../../00-navigation/S269.md) suggested reading the phase digit in two distinct ways before trying to glue the seams. The previously proved \((1,1)\) run count \(q+2\) for the distinct folded clock \(m=2q,\ q\) odd, uses complement parity instead; it does not explain the prime-power tree.

The [exact replay](../../04-computation/experiments/collatz_prime_power_phase_transfer_runs_20261210.js) enumerates 66,087 balanced level boards at clocks \(4,8,9,16,32\), checks the literal phase-transfer graph on the low-run boards, and verifies 45 larger constructions. The all-order argument is independent of those checks. It concerns symbolic endpoint content, not a theorem about actual Collatz orbit convergence.
