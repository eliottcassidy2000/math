# Exact run minima for multiclock Collatz staircases

In the positive homogeneous endpoint chart, fix a clock \(m\), an [optimal omitted spectrum](collatz_cyclotomic_minimal_directions_20261210.md), and a feasible primitive direction \((A,B)\). Call a full prime-power clock **pure** if it is used at its own order \(q=p^e\), or **twisted** if it is used at \(2q\) in the singly-even case. When there is at least one twisted clock, do not count the automatically supplied order 2 as a separate clock. Otherwise order 2, if present, is a pure clock. Let \(c\) be the resulting count. The previous capacity theorem says exactly that \(A,B\ge c\).

For \(c\ge2\), the minimum number of runs of each color is **independent of the feasible direction** and is given by the following finite signed-cycle formula. In particular for \(m=2q\), \(q=p^e\) odd, the pure spectrum \(\{2,q\}\) has minimum **\(3q\)** in every feasible direction. The folded spectrum \(\{2,2q\}\) already has global minimum \(q+2\) by [low-run grid contraction](collatz_prime_power_phase_transfer_runs_20261210.md); hence \(q+2\) is the exact overall minimum for **every odd prime power \(q\)**, with the folded spectrum strictly better.

## The signed-cycle cost

For each clock write \(v_i=1/2-1/p_i\), where \(p_i\) is its underlying prime. Put the \(c\) clocks in any cyclic order, pick a seam, and choose signs \(\sigma_i\in\{1,-1\}\). Define \(\epsilon_i\) for the transition from \(i\) to \(i+1\) as follows:
\[
 \epsilon_i=\begin{cases}
 0,&\text{the types differ},\\
 -1,&\text{both are twisted and the transition is at the seam},\\
 +1,&\text{otherwise}.
 \end{cases}
\]
Count all \(c\) transitions, including the seam, so \(c=2\) has two transitions between its two clocks. The sharp minimum is
\[
                  r_{\min}
          = m\left(\frac{3c}{4}+
                   \min_{\text{orders},\,\sigma}\sum_{i=1}^{c}
                       \epsilon_i\sigma_i\sigma_{i+1}v_i v_{i+1}\right).       \tag{1}
\]
This is an exact finite expression depending on the primes and twists, not on the exponents except for the common factor \(m\). A subset dynamic program with state (chosen clocks, last clock, last sign) computes the inner minimum after fixing the first clock and sign, and charges the twisted sign on closing the cycle. Alternatively, for a fixed order the signs can be removed: each maximal same-type path can alternate its signed products freely. In the all-pure case there is one sign obstruction precisely for odd \(c\); in the all-twisted case there is one precisely for even \(c\). In an obstructed cycle choose one positive product on an edge of least weight \(v_i v_{i+1}\). A zero edge can carry the obstruction for free.

For example two pure clocks based on distinct primes \(p,q\) give \(m(1+1/p+1/q-2/(pq))\). Two twisted clocks, or a pure and a twisted clock, give \(3m/2\). The prime-power and one-slot folded cases \(c=1\) obey their previous distinct laws; (1) does not apply to adjacent copies of the same coordinate.

## Why only the extrema of adjacent height schedules matter

At a horizontal unit position \(x=Ak+\xi\), use relative height \(H_\xi(k)=y-Bk\). The [clock partition](collatz_cyclotomic_minimal_directions_20261210.md) in a fixed slot \(\xi\bmod A\) consists of the indicators of the distinct relative heights. At any active slot all nonconstant packets use the same clock, since distinct axes have intersecting positive support by CRT (conditionally on each parity row if folded). A constant-one packet cannot share the slot. When a twisted packet is present, its conditional support masses in the two parity rows sum to one and both are positive. All nonempty packets in that slot are twisted; a parity-only packet would occupy a whole row and a pure odd packet on another axis would intersect it. Since the slot partitions both parity rows, there are exactly two relative heights and their high indicator is one binary \(q\)-clock XOR the parity. A pure slot depends only on its own coordinate, so its set of possible heights is also the same in every parity row when purity occurs in a folded spectrum.

Choose one active horizontal slot for each required clock. Sort the chosen slots by \(\xi\) and read their relative heights \(H_i(k)\) over a complete period of \(k\). For the seam use \(H_{c+1}(k)=B+H_1(k+1)\). For each \(i,k\), the staircase forces \(H_i(k)\le H_{i+1}(k)\). Adjacent chosen clocks are distinct, hence independent under uniform \(k\), or independent conditionally on parity if some clock is twisted. Since the two height ranges do not depend on the parity, the inequality for every \(k\) implies that the maximum left height is at most the minimum right height. If the endpoints agree for some \(k\), they must meet at this extreme touch.

The number of horizontal runs is the number of strict rises of the actual height between successive horizontal unit edges, over the cyclic word. The arcs between the successive chosen slots partition these transitions. Each arc contributes at least one rise when its endpoints differ. Thus, writing \(P_i\) for the probability that the left endpoint is at its maximum and the right endpoint at its minimum, we always have
\[
                          r\ge m\sum_i(1-P_i).
\]
This bound does not assume that a run meets only one clock: it charges disjoint transitions, not edges or overlapping sets of runs.

For a pure coordinate \(q=p^e\), each nonempty height packet has mass at least \(1/p\), and in fact an integer multiple of \(1/p\). To see this, its binary polynomial has no nonconstant Fourier order below \(q\) on that coordinate. Reduction modulo \(T^{q/p}-1\) must have all coefficients equal, so each residue has the same positive number of ones. The same argument applies separately to a twisted parity row upon removing its sign. At a pure slot let \(a_i,b_i\) be the masses of its top and bottom heights. Then \(a_i,b_i\ge1/p_i\) and \(a_i+b_i\le1\). At a twisted slot the top and bottom are complementary within each row, and the odd row swaps the even row. Write its even top mass as \(1/2+z_i\) with \(|z_i|\le v_i\).

All coefficients of the objective \(\sum P_i\) in the pure top and bottom masses are nonnegative. In maximizing the relaxed bound one can therefore take \(a_i+b_i=1\), so write \(a_i=1/2+z_i,\ b_i=1/2-z_i,\ |z_i|\le v_i\) in pure slots too. With parity averaged, a pure-pure edge gives \(P_i=(1/2+z_i)(1/2-z_{i+1})\); a mixed edge averages away the twisted offset; a twisted-twisted edge gives \(P_i=1/4-\epsilon_i z_i z_{i+1}\), with the sign flipped exactly across \(k\mapsto k+1\). The linear terms of the pure offsets cancel around the circle. Hence \(\sum P_i=c/4-\sum\epsilon_i z_i z_{i+1}\). As \(c\ge2\), this is affine in each individual \(z_i\) with the others fixed, so a maximum can be taken at \(z_i=\sigma_iv_i\). This proves (1) as a lower bound for every staircase and every feasible direction.

## A construction where every charge is exact

Take the optimizing order and signs. Use \(c\) consecutive horizontal slots, choose positive integer widths \(w_i\) summing to \(B\), and set the base height of slot \(i\) to \(w_1+\cdots+w_{i-1}\). Its actual relative height is that base plus \(w_i\) times the desired high indicator. A pure indicator is \(\mathbf1_{0\le k\bmod q<q/p}\) or its complement according to \(\sigma_i\); for a twisted clock XOR this with \(k\bmod2\). These are exactly the pure and twisted spectra by the [explicit clock construction](collatz_cyclotomic_minimal_directions_20261210.md). If \(A>c\), assign each unused slot the height of the last active slot in that cell. The next active minimum equals the previous active maximum, also at the seam since the widths sum to \(B\). Thus the whole staircase is monotone. Between two selected slots there is exactly one rise if their endpoints differ and no rise if they agree. Their equality probabilities attain the optimization, giving (1) literally. The union of the active nontrivial orders is the specified spectrum and has lcm \(m\), so the word is primitive by the endpoint lcm criterion. Horizontal and vertical run counts agree around the cyclic word.

The [exact replay](../../04-computation/experiments/collatz_multiclock_minimum_runs_20261210/replay.js) optimizes 13,568 signed cyclic orders and checks 261 primitive-direction constructions across 830,991 horizontal steps. It reads the packet spectra by exact divisor-stratified Parseval sums. [S200's physical fibers](../../00-navigation/S200.md) suggested charging observable transitions rather than a nominal slot cover; [S217's construction limits](../../00-navigation/S217.md) suggested solving runs independently of expanded word length; [S230's prime kernels](../../00-navigation/S230.md) suggested retaining distinct clock types rather than collapsing the lcm data. The [wrapped Pollock path parity](pollock_vertical_wrapped_rank_20261210.md) prompted retaining the twisted seam rather than assigning it a linear order sign. This concerns symbolic endpoint cancellation, not actual Collatz orbit convergence.
