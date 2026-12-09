# Square-sum prime ports, reversible ternary quotients, and the rehearsal at 65

The three structures here preserve different things: a square-sum port reads exact factor pairs, a tournament seam retains the entire subset cube, and a Ferrers boundary keeps just the information that crosses a cut. This extends the [one-carry 8–9 fork](squaresum_ferrers_routed_zeckendorf_fork_20261209.md), the [old 61/63/65 tournament flanks and ternary kernel board](zeckendorf_ferrers_ternary_double_carry_20261208/README.md), the [all-prime tournament content atlas](all_prime_tournament_geometry_20261103/README.md), and the [Farey edge certificate](fermat_farey_edges_and_berggren_leg_fence_20261209.md). [Exact replay](../../04-computation/squaresum_prime_ports_and_65_replay_20261209.js).

## 1. Read all factor pairs from two marked ports

Let \(G_N\) have vertices \(1,\ldots,N\), with an edge between distinct integers with square sum. For odd \(n>1\) mark the ports \(1,4n+1\). A common neighbor \(y\) gives
\[
 y+1=a^2,\qquad y+4n+1=b^2,\qquad b^2-a^2=4n.
\]
The two roots have the same parity, and since \(n\) is odd they must both be even (odd squares agree modulo 8). Thus \(u=(b-a)/2,\ v=(b+a)/2\) are odd positive factors of \(n\) with \(u<v\). Conversely each such factor pair gives exactly the path
\[
 1\ \longleftrightarrow\ (v-u)^2-1\ \longleftrightarrow\ 4n+1.
\]
Its intermediate vertex is positive and is \(3\bmod4\), unlike either port. This both prevents a loop and proves that the two reflections really are legal graph edges. The \(u=v\) pair is the missing zero-label wall, registered separately by the edge \(1\sim n-1\), which says exactly that \(n\) is a square. Hence
\[
 \tau(n)=2\,|N(1)\cap N(4n+1)|+\mathbf1_{1\sim n-1}
\]
in the infinite graph. Passage in either direction retains the same ordered factor pair recovered from the two square labels. By contrast, treating the length-two move as just a translation loses the particular factor pair that implemented it.

**A finite prime threshold.** For every odd \(n\ge7\), put \(N(n)=\max(4n+1,\lfloor n^2/9\rfloor)\). Then \(n\) is prime iff both the square flag and the common-neighbor set in \(G_{N(n)}\) are empty. A prime has only the trivial factor pair, whose intermediate vertex \(n^2-2n\) lies beyond that cutoff. For an odd nonsquare composite, take a proper pair \(3\le u<v\). Then \(v-u=n/u-u\le n/3-3\), so its intermediate vertex is already visible. Squares are independently caught by the square flag. At \(n=3,5\) the trivial intermediate vertex is already visible at the endpoint cutoff, and \(n=1\) is outside the rule. This is a precise early exception for this port readout, not a claim that global edge chaos disappears.

The scale is essentially sharp for these fixed ports: along \(n=3q\) with \(q>3\) prime, its only proper pair arrives at \((q-3)^2-1\sim n^2/9\). More generally the first arrival is controlled by the proper divisor nearest \(\sqrt n\), since \(n/u-u\) strictly decreases until \(\sqrt n\). The last arrival always comes from \(1\cdot n\). This exposes prime factor geometry, not a faster primality algorithm or a new theorem on prime gaps.

## 2. The micro experiment at 65

The actual arithmetic case \(65=5\cdot13\) has \(65=9^2-4^2=33^2-32^2\). At **graph order 65**, a gap of 65 has no possible two positive endpoints. At the very next order the proper factor is visible as the literal path \(1\to15\to66\) with square labels 16 and 81. In the scaled fixed-port decoder the proper-factor intermediate is **63**: \(1\to63\to261\), with square labels 64 and 324. The trivial intermediate is 4095. Moving the start to 3 moves the same intermediate down to **61**, leaving the labels unchanged: \(3\to61\to263\). Thus the old flanks have an actual square-reflection realization here, independent of the fact that each of 61, 63 and 65 also appears as a tournament path count. At 61 the prime's only original decoder midpoint is 3599; at 63 the full midpoint list is \(3,323,3843\); at 65 it is \(63,4095\).

The archived tournament at count 65 is the opposite-direction seam through a six-site transitive core. Write the caps \(a,b\), put \(a\to M\to b\) for the core \(M\), and add \(b\to a\). For a core of size \(m\ge1\), there is one straight path avoiding the reversed seam. Every other path is
\[
 \text{increasing }S\ \to b\to a\to\ \text{increasing }(M\setminus S),
 \qquad S\subset M
\]
where the empty or full subset is allowed. This gives \(H_m=1+2^m\); the older 65 is \(m=6\). Appending a core site doubles all seam histories, with a canonical two-to-one forgetful map, and leaves the straight path fixed: \(H_{m+1}=2H_m-1\). This is a literal self-replication rule rather than an extrapolation from 65.

The common neighbors of any pair of marked graph ports can themselves be used as this ordered spine. Sort them by height and orient acyclically; add the two seam caps. This realizes the cumulative divisor deck as \(1+2^{C_N}\) once the common-neighbor count \(C_N\) is positive. The orientation is a constructed completion, not an orientation of all square-sum edges. It accounts for which factor threshold adds each new bit; it does not say that unpointed tournament counts test primality in general.

## 3. A reversible 64→27 quotient and the Ferrers repair to 21

Group six consecutive spine positions into three adjacent pairs. For each subset record its three pair loads, \(r_i\in\{0,1,2\}\). The \(64\) seam histories become \(27\) ternary states of weights \(\mu(r)=\prod_i\binom2{r_i}\). Keep the one straight path separate. Use the **edit graph on paths** in which moving one vertex across the seam toggles one subset bit. From any representative of \(r\) there are exactly \(2-r_i\) forward additions in direction \(i\) and \(r_i\) reverse removals. The quotient preserves both numbers and satisfies
\[
 \mu(r)(2-r_i)=\mu(r+e_i)(r_i+1).
\]
So the directed extension counts are exact, for any sequence of prescribed coordinate moves, even though the original bit is not always recoverable. The tournament has a converse identification swapping the caps and reversing core order; reverse the traversal as well and the subset becomes the reflected complement. On the quotient this is \(r\mapsto(2-r_3,2-r_2,2-r_1)\). One can reduce further to the total load if one needs only the total add/remove counts, not the three directional counts.

For the [Zeckendorf](https://arxiv.org/abs/1207.4497) restriction, start from the **same** six positions but read adjacent pairs as \(0=00,L=10,R=01\). The load-2 state is forbidden within a pair. The only forbidden adjacent pair of symbols is \(R\mid L\), where the two ones touch across the seam. In the order \(0,L,R\) the transfer matrix is \(J-e_R e_L^\top\); exchanging \(L,R\) transposes it. A block intended to face both directions normally needs its first and last boundary bits; a block of length at least three can realize all four boundary pairs. Reading only the number of ones conflates opposite behavior in \(01,10\).

A minimal repair when only the loads are asked for is the **live run splitter**. In each active run of \(\ell\) consecutive load-1 blocks, the orientations must be \(L^kR^{\ell-k}\) for \(0\le k\le\ell\). Thus it is an interval of \(\ell+1\) choices, an explicit Ferrers row. Reversing the word interchanges \(L,R\) and \(k\leftrightarrow\ell-k\). If one neighboring boundary is fixed active, it can pin the splitter to an endpoint; if both require opposite endpoints, that run is impossible. Runs separated by 0 have independent splitters. For six positions the resulting legal count is \(21\), not 27 or 64. In general the same count is \(F_{2m+2}\) for \(m\) adjacent pairs, by the two-state recurrence of binary words with no adjacent ones. This is a reversible compression of interface questions, not an identification of the three counts. The old rail \(H\mapsto3H\) by joining a directed triangle is another genuine product move, separate from the subset doubling and from deleting Zeckendorf digits.

## 4. Exact self-embedding, and what the mark prevents you from losing

Square dilation is an induced embedding \(G_N\hookrightarrow G_{t^2N}\) on \(x\mapsto t^2 x\); an integer multiplied by \(t^2\) is a square iff it was already a square. Hence the finite graph on \(1,\ldots,65\) (including the checked Hamiltonian cycle in the replay) recurs at every scale \(9^k\). The four named vertices \(1,63,261,4095\) of the complete 65 factor deck have distinct 3-free parts, so their \(9^k\)-copies are even vertex-disjoint. The marked input scale recovers the same number by dividing the port gap by \(4\cdot9^k\); ignoring it mistakes a larger composite index for the original local factor geometry.

There is little freedom in this affine picture. If \(x\mapsto ax+b\) with positive integer \(a\) sends all sufficiently large square-sum edges to square-sum edges, then \(ak^2+2b\) is square for all large \(k\) (use the endpoints \(1,k^2-1\)). Differences of consecutive positive roots tend to \(\sqrt a\); being integers, they eventually stabilize, so \(\sqrt a\in\mathbb Z\). Then square spacing forces \(b=0\). This makes the square-scaled recursion genuine, while ruling out arbitrary translated fractal copies of the full graph.

The finite replay verifies the divisor decoder for all positive odd indices 3 to 2001, the prime threshold against trial division on 998 inputs, the full 65 tournament by path enumeration, mutual flow on the ternary quotient, all 21 Zeckendorf words, and the actual square-sum cycle at order 65 with five scaling factors. It distinguishes three independent scales: when an arithmetic factor is first visible, how many path histories survive a tournament projection, and which Fibonacci boundary orientation a cut still needs.
