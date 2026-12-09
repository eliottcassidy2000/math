# Collatz descent packets: guard, affine bias, and reusable target

**Result.** A Collatz certificate can be a short instruction with a named lower target, or a residue-guarded packet that can be verified and composed without keeping intermediate heights. There is an effective polynomial bound on the *source size needed to pay the bias* at the first coefficient descent. Conversely, there are explicit convergent seeds with arbitrarily long initial ascents. The [tournament carrier](CARRIER.md) gives two ways to encode these packets: nearly optimal order for a named square-sum ring, or a fixed prime Hamiltonian count with unmarked proof freedom. Neither proves universal Collatz descent or unrestricted Chan–Pak.

Inherit the [fixed-word Collatz inverse](../chanpak_collatz_mrb_fibers_20261116/COLLATZ_TOWERS.md), [phase-conditioned stopping subtree](../collatz_stopping_phase_subtree_20261209.md), [descent-cone census](https://github.com/eliottcassidy2000/math/commit/5cf951f8026567493d272f4593620871fefcc465), [guarded renewal](../target_collatz_transitions_20261113/collatz/PROOF.md), [first-25 square-sum wedge](../zsigmondy_strong_packets_square_wedge_20261208/README.md), [faithful but stretched micro/macro geometry](../session140_collatz_hexagonal_geometry_20261102/README.md), [radix state theorem](../arithmetic_transport_tournaments_20261209/RADIX.md), and [strong-order return rings](../chanpak_return_ring_order_intervals_20261209/README.md). [Tao's theorem](https://arxiv.org/abs/1909.03562) on almost-bounded orbits in logarithmic density is separate from both the finite certificate and universal descent.

## 1. The smallest exact chart for a prescribed packet

Use the shortcut \(T(n)=n/2\) when even and \(T(n)=(3n+1)/2\) when odd. For a prescribed parity word \(w=(\epsilon_0,\ldots,\epsilon_{k-1})\), let \(s=\#\{i:\epsilon_i=1\}\) and let the odd indices in ascending order be \(i_1,\ldots,i_s\). Its affine packet is
\[
 M=2^k,\quad d=3^s,\quad b=\sum_{j=1}^s 2^{i_j}3^{s-j},\qquad
 T^k(n)=\frac{dn+b}{M}.
\]
The word is legal at exactly the inputs \(n\equiv r_w=-b/d\bmod M\). One can prove the unique word per residue inductively: shifting a legal input at length \(k\) by \(2^k\) shifts its output by \(3^s\), an odd number, so exactly one dyadic lift has a prescribed next parity. The affine output being integral is the same single residue class since \(d\) is odd. This is exact for positive input; no sign or branch condition is being skipped.

The triple \((k,s,b)\) itself recovers the word. The least odd index is \(v_2(b)\) since it has an odd coefficient and all remaining terms have higher valuation. Subtract \(2^{i_1}3^{s-1}\), repeat, and check that the resulting indices strictly increase, are below \(k\), and exhaust the sum. For \(s=0\) require \(b=0\). Thus the coefficient registers can be verified without simulating heights, and no independent parity tape needs to be stored alongside them. Conversely \((k,r_w)\) is precisely \(k\) bits of word data when \(k\) is given, not another \(k\) bits of input: if an input \(n\) is stored using the parity word as its low address, store only \(\lfloor n/2^k\rfloor\) for its high part. A full proof can choose between this compressed word mode and a depth-only mode (store \(n,k\), recompute the word). The latter is a storage/verifier trade, not evidence obtained from a graph count.

Composition is an exact registration rule. If \(w'\) is a second packet with \((M',d',b')\), then
\[
 (M,d,b)\ {\buildrel w'\over\longmapsto}\ (M'M,d'd,d'b+Mb').
\]
For \(n=r+Mj\) with the first guard, put \(m_0=(dr+b)/M\). The combined guard is simply \(j\equiv d^{-1}(r_{w'}-m_0)\bmod M'\); the child moves on the step-\(d\) lattice, not on the old dyadic lattice. The inverse matching a named positive child \(m\) is \(n=(Mm-b)/d\), integral on its corresponding ternary residue. The earlier inverse positivity proof holds: nonpositive integers stay nonpositive under both branches, so a positive output and an integral guarded inverse force positive input. To use it for *descent*, also require \(m<n\). Thus a verified lower target can be stored once and reused by every source packet that points to it. Strict inequality makes the resulting proof graph acyclic, regardless of eventual orbit coalescence.

## 2. An exact bias bound at the first coefficient crossing

Let \(w\) be a first coefficient crossing: for every proper prefix \(j<k\), \(3^{s_j}/2^j\ge1\), while \(d/M=3^s/2^k<1\). Here \(s_j\) counts odds in the first \(j\) symbols. All proper prefixes then stay at or above the initial positive \(n\), because the additive term is nonnegative. At the final step the exact threshold is \(n>b/(M-d)\).

The first-crossing assumption gives a much smaller bound on the bias than bounding the orbit heights:
\[
 \frac bd=\sum_{j=1}^s\frac{2^{i_j}}{3^j}
         =\frac13\sum_{j=1}^s\left(\frac{3^{s_{i_j}}}{2^{i_j}}\right)^{-1}
         \le s/3 .
\]
Consequently putting \(\Delta=k\log2-s\log3>0\), the debt is at most
\[
 b/(M-d)\le \frac{s}{3(e^\Delta-1)}.
\]
In particular by [Matveev's lower bound for a nonzero linear form in logarithms](https://doi.org/10.1070/IM2000v064n06ABEH000314) there are effective absolute \(C,A>0\) such that the debt is at most \(C k^{A+1}\), uniformly in the *position* of all odd bits. Apply the fixed-number bound to \(\log2,\log3\), with integer coefficients of magnitude at most \(k\); the empty all-even crossing has no bias. Thus whenever \(n>C k^{A+1}\), the first coefficient crossing at depth \(k\) is the **actual first descent**. The point is the polynomial-in-depth cutoff; the constants are not asserted small. An actual earlier descent cannot occur without a coefficient drop. This gives a rigorous horizon for dropping the bias register and a well-defined exceptional task when the horizon is insufficient. It does not prove that each positive integer crosses that coefficient line at any depth.

There is also a useful ordinary finite-scale bound. For \(k=\lfloor\log_2 X\rfloor\), if \(s\le\lfloor k/\log_2 3\rfloor-1\), the final slope is at most \(1/3\). For *any* word with \(s\) odd indices, placing all odd digits at the end bounds \(b\le2^{k-s}(3^s-2^s)\) termwise. Hence \(b/M\le(3/2)^s-1\le X^{1-\log_3 2}\). For large \(X\), every such residue class gives \(T^k(n)<n/2\) throughout \([X,2X]\). The other residues number \(O(2^{kH_2(\log_3 2)}/\sqrt{k})\) by the upper binomial tail and Stirling, where \(H_2\) denotes binary entropy. Each residue occurs at most three times in the interval. This is an explicit shrinking count of **uncovered macro-packets**, not a way to remove the last exceptional inputs or assume the residues of a single orbit are random.

## 3. Arbitrarily long forced ascents in the certified basin

Let \(y>0\) be any already certified terminating seed with \(3\nmid y\), and choose any ascent length \(a\ge1\). Pick \(j\ge1\) with \(2^j y\equiv-1\bmod3^a\) and set
\[
 m=(2^j y+1)/3^a,\qquad n=2^a m-1.
\]
There is one valid \(j\) class modulo \(2\cdot3^{a-1}\): 2 is primitive mod \(3^a\) by the order modulo 3 and \(v_3(2^2-1)=1\). The exponent can be solved digit by digit, testing three lifts of its old residue at each new power of 3. The first \(a\) shortcut steps of \(n\) are all odd and increasing: \(T^i(n)=3^i2^{a-i}m-1\) for \(0\le i\le a\). The endpoint \(2^j y\) is even and then unwinds to the already certified \(y\). For \(y=1\) the choice \(j=3^{a-1}\) works directly.

For fixed \(a\) and all sufficiently large admissible \(j\), the first descent is at \(k=\lfloor a\log_2 3\rfloor+1\). Indeed after the odd run the ratio \(T^a(n)/n\) approaches \((3/2)^a\) from above, not a power of two. The first number of subsequent halvings taking it strictly below \(n\) is therefore \(\lfloor a\log_2(3/2)\rfloor+1\). So arbitrarily long packet needs occur even in an explicitly terminating family that can share one final proof. This gives a positive reason to allow variable tournament sizes or a compressed run packet; it is not a candidate divergent family.

Example exact shortcut first-descent chain for 27, annotated as \((n,k,\text{child})\):
\[
 (27,59,23),(23,5,20),(20,1,10),(10,1,5),(5,2,4),(4,1,2),(2,1,1).
\]
The [carrier](CARRIER.md) actually installs the datum \((27,59)\) in a square-sum-anchored tournament of order 38 whose Hamiltonian count is prime. Decoding the next packet and verifying it are separate from merely recognizing the number 38 or its path count.

[Replay](replay.cjs) checks exact guard uniqueness, affine composition and bias, long ascent certificates, the order-38 ring, count-neutral atoms, and the prime counts used in the examples.
