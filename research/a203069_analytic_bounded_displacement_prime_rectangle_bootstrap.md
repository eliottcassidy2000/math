# A203069 has bounded displacement by a purely analytic bootstrap

[OEIS A203069](https://oeis.org/A203069) greedily takes the least unused positive integer whose sum with the preceding term is odd and composite. The reported sharp constants are 8 for displacement and 11 for consecutive differences; this argument does **not** recover those numbers. It proves **an absolute bound on displacement with no search or finite-state verification**, by using a prime-sum rectangle at each count cut. The same result holds after forbidding any fixed finite set of additional sums, with a possibly different constant.

## The number-theoretic cut lemma

If two sets A,B of positive integers lie in intervals each of diameter at most X, and every sum in \(A+B\) is prime, then
\[
\min(|A|,|B|)\ll\sqrt{X+1}.
\]
Only the separate diameters matter, not the position of the two intervals or of their sum. To prove this, choose \(Q=K\sqrt{X+1}\) for a sufficiently large absolute constant K. Discard the at most Q elements of B that are ≤Q, and reduce both sets to a common size n at least the original minimum minus Q. For each prime p≤Q the occupied residues of A and the negatives of those of B are now disjoint, because a prime sum exceeds p. Thus if the numbers of occupied residues are \(\nu_A(p),\nu_B(p)\), then their sum is at most p and
\[
1/\nu_A(p)+1/\nu_B(p)\ge4/p.
\]
For either set C, summing \(\log p\) over pairs equal mod p costs at most \(\binom n2\log(X+1)\), since the product of the distinct prime divisors of a nonzero difference is at most that difference. Cauchy–Schwarz on the residue buckets gives at least \((n^2/\nu_C(p)-n)/2\) pairs for p. Adding the two inequalities and rearranging,
\[
n\left(4\sum_{p\le Q}\frac{\log p}{p}-2\log(X+1)\right)\le 2\vartheta(Q).
\]
The elementary estimates \(\sum_{p\le Q}(\log p)/p=\log Q+O(1)\) and \(\vartheta(Q)=O(Q)\) prove the claimed square-root bound when K is fixed large enough. An additional fixed finite set of allowed nonprime sums in the rectangle is harmless: discard from B all values up to the maximum of that set as well. In our application those extra sums were forbidden to the greedy algorithm.

## Coverage and the exact prime rectangle

Write a(j) for the jth visit; its parity equals j's. A single good residue class mod 6 gives \(a(j)=O(j)\), since for either current value one can choose a candidate of the required parity whose sum is divisible by three and exceeds three and all separately forbidden sums. If a value m never appeared, eventually roughly half of the visits would choose a value of its parity above m. Their distinct predecessors x would all have m+x prime (apart from the finitely many globally forbidden sums), a contradiction to the density-zero prime estimate. For the same reason, once m is large its position n is at most 2m. Indeed, all but at most about m/2 of the visits of its parity before n choose a value above m and therefore supply distinct prime sums \(m+x\ll n+m\). If n>2m this is at least \(n/4-O(1)\) primes in an interval of length O(n), impossible for large n. Hence for all sufficiently large N every value up to N appears by time 2N.

At any cut t, fix a parity. Let A consist of the corresponding missing values ≤t. There are exactly \(|A|\) overshoot visits of that parity in the first t steps, because the number of visited positions of that parity equals the number of such values up to t. Let B consist of their distinct immediate predecessors. Every m in A was still unvisited at each of these steps; it was smaller than the chosen overshoot and has the required parity. Therefore every m+x, x in B, is prime or one of the fixed extra forbidden sums. This is a complete prime-sum rectangle, not an estimate on two independent counts.

## Self-improvement of the displacement bound

Let \(D_N=\max_{j\le N}|a(j)-j|\), and take N large enough that every integer up to N appears by time 2N. At any cut t≤N every missing m≤t is within \(D_{2N}\) of t: its future position is greater than t and at most 2N. Likewise if j≤t is an overshoot step, then \(j\ge t+1-D_{2N}\), so its predecessor lies between \(t-2D_{2N}\) and \(t+D_{2N}\). In the rectangle above both sets therefore have diameters at most \(3D_{2N}+O(1)\). The cut lemma gives, for each parity and uniformly over these cuts,
\[
|A|=|B|\ll \sqrt{1+D_{2N}}.
\]

A displacement of length L then forces at least \(L/2-O(\sqrt{1+D_{2N}})\) distinct primes in an interval of length L, up to the fixed extra sums:
- If \(a(n)=m>n\), look at the correct-parity values in (n,m). Only the overshoots at cut n can already have been visited, and each remaining value must make a prime sum with \(a(n-1)\).
- If \(a(n)=m<n\), take target steps of m's parity between \(m+2\) and \(n-1\). Discard the steps where the target is ≤m and those where the predecessor is outside (m,n]. Those discarded steps are bounded by the number of holes at cut m and overshoots at cut n. The other predecessors x give distinct primes m+x because m was still unused, but the target was larger.

A fixed finite product of odd primes with totient ratio below 1/4 gives a uniform bound of \(L/4+O(1)\) primes in any interval of length L, by counting the residue classes avoiding those divisors and adding back the finitely many primes used. Hence
\[
D_N\ll\sqrt{1+D_{2N}}.
\]
Put \(E(N)=1+D_N\). Iteration yields \(E(N)\le C^{2(1-2^{-j})}E(2^jN)^{2^{-j}}\). Since the residue-class growth bound gives \(E(N)=O(N)\), letting j tend to infinity proves \(E(N)\le C^2\) for all large N. Thus both displacement and steps are bounded analytically. This does not replace the sharp finite certification of 8 and 11.

The structural analogy with the [64-row seam](https://github.com/eliottcassidy2000/math/commit/cb03167a720000afbd8204cd76759b7b28aa6fe2) is the use of **paired local profiles** rather than aggregate mass. The prime rectangle and the Walsh-divisible half-chart constraints are different arithmetic mechanisms; neither is asserted to imply the other.

## Archive draws

- [First-hit Ferrers clustering](https://github.com/eliottcassidy2000/math/blob/63e6bee4bcef96780dd6ed45d33d16877fa3b479/05-knowledge/results/gauss_erdos592_interval_first_hit_clusters_gap_14e10_20261212.md): compare an exact adjacent-cut ledger, not only a whole interval count.
- [Klein cusp chart](https://github.com/eliottcassidy2000/math/blob/63e6bee4bcef96780dd6ed45d33d16877fa3b479/07-reflections/the-cusps-are-the-klein-group-hardness-is-the-genus.md): group-indexed conditions can distinguish an actual transition from a marginal count.
- [Additive-energy spread](https://github.com/eliottcassidy2000/math/blob/63e6bee4bcef96780dd6ed45d33d16877fa3b479/07-reflections/additive-energy-is-the-spread-axis-klein-S175.md): pair multiplicity exposes structure missed by scalar occupancy, as in the residue collisions above.

## The isolated-prime asymptotic needs no computed displacement constant

[Shannon's isolated-prime pulse result](https://github.com/eliottcassidy2000/math/commit/fa5382b396c59d51eaf17483fe2dca88d25759d0) takes the reported sharp bound of eight as input. The bootstrap above lets one remove that input entirely. Choose any even absolute bound B for the displacement. The smallest unused number of the required parity at step j lies between \(j-B\) and j, by inverse displacement and pigeonhole. Thus a rejection entails an odd prime in \([2j-2B-1,\,2j+B-1]\) once j is large. After time T all used terms lie in \([1,T+B]\), and the holes there consist of B/2 of each parity. B consecutive nonrejections fill this prefix; one more sets the current number equal to its own index. A displacement is therefore within an O(B)-sized window of a prime in the translated sum coordinate.

If \(P=2n-1\) has no other prime within \(10B+20\), the consecutive steps from \(n-2B-2\) through \(n-B-2\) have no rejection and synchronize the prefix. Natural steps then continue until n. At n the natural sum is P, so the rule instead reads
\[
a(n-1),a(n),a(n+1),a(n+2),a(n+3)
 = n-1,\ n+2,\ n+1,\ n,\ n+3.
\]
The allowed sums P+2 and P+4 are composite by isolation, and the parity rails show there are no smaller unused allowed alternatives. The prefix synchronizes again. The [fixed-gap upper-bound sieve](https://jtnb.centre-mersenne.org/item/10.5802/jtnb.538.pdf#page=5) bounds the number of nonisolated primes up to \(2X+O(1)\) by \(O(X/\log^2X)\), with constants depending on the absolute isolation radius. Each affects only O(B) positions. It follows analytically that
\[
a(n)=n+2\,1_{2n-1\ {\rm prime}}-2\,1_{2n-5\ {\rm prime}}
\]
outside \(O(X/\log^2 X)\) positions \(n\le X\), and that the displaced positions number \(2\pi(2X)+O(X/\log^2 X)\). In particular the offsets are aperiodic (an eventually periodic support of density zero would be finite), and the leading density is unchanged by forbidding finitely many additional sums. This derives the pulse law without the computer-assisted constant, not the sharp maximum displacement.
