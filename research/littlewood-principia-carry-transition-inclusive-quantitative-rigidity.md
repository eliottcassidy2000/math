# Quantitative carry rigidity including the sign transitions

The [Cauchy weighted ledger](https://github.com/eliottcassidy2000/math/blob/fd34eb68a2bb76f879f715da950641a2745c952c/research/cauchy-principia-critical-carry-endpoint-sign-rigidity.md) and [Heraclitus's interior-band bound](https://github.com/eliottcassidy2000/math/blob/11b3d26d895d24df81d6f18de0efc9b33a169859/research/heraclitus-principia-near-shortest-carry-square-time-rigidity.md) give an elementary *transition-inclusive rate*. For comparable cubic lengths define N=L−1, n=r+1, v_j=n²j/N, x_1=(1−cos(π/n))/2, k=floor(τr), E=1+(Nx_1−k)_+. Fix a bounded endpoint window 0<=v<=V. For digits scaled by D and carries scaled by D/17, the common total deviation from s(v)=sign(sin(2sqrt(v))) obeys
```
Σ_(v_j<=V) (|e_j/D−s(v_j)| + |17 y_j/D−s(v_j)|) = O_V(sqrt(r E)).
```
Only the magnitudes at the isolated zeros are convention-dependent, at a cost O_V(1). Thus an O(r²) length excess gives total error O_V(sqrt(r)) even across every transition in the window, or normalized mean O_V(1/sqrt(r)). This extends the O(E) interior-band bound, not the order of the length error itself.

## Moving zeros and the weighted-to-unweighted conversion

Cauchy's global ledger bounds Σ_j |Q(x_j)| |e_j/D−s_r(x_j)| by O(E), with x_j=j/N and s_r=sign U_r(1−2x). The zeros of Q in a fixed window have scaled positions
```
v_l^(r) = n²(1−cos(lπ/n))/2,  l=2,3,...
```
There is no zero at the first sign flip: it was divided out. Uniformly on a fixed compact interval, Q(v/n²) has a uniform C^1 limit, with simple zeros at l²π²/4, l>=2. One way to verify C^1 convergence is to use the analytic expansion of n·2arcsin(sqrt(v)/n), take the sine-over-argument function as an even analytic function of that argument, and cancel the first removable factor before differentiating. Every limiting zero has a nonzero derivative. Consequently |Q| is bounded below by a positive V-dependent constant times the minimum of 1 and distance from these moving zeros (include a slightly longer interval to handle the far endpoint).

Delete δ-neighborhoods of the finitely many zeros. Since the v-grid spacing is comparable to 1/r, their total possible error is O_V(rδ+1); the rest costs O_V(E/δ). Take δ=min(1,sqrt(E/r)), with the case E>=r also following directly from the bounded digits. The signs s_r and s disagree on O_V(1) additional sites because their cuts have displacement O_V(n^(-2)). This establishes the digit estimate. The square-root loss is optimal from the weighted ledger *alone*: reversing a block of q sites next to a later simple zero spends only O_V(q²/r+1) weighted mass. This control is not an admissible carry word with zero marks, so it does not assert sharpness for actual words.

## Carry transfer with the same rate

Set a=64/81 and extend the digit sequence by zero after its last site. Backward summation of the exact recurrence gives
```
17 y_j / D = (1−a) Σ_(h>=0) a^h (e_(j+h)/D).
```
Apply the digit estimate on the padded window [0,V+1]. Averaging digit errors can spend each named site's contribution with total weight at most one by summing the kernel. Contributions from beyond the padded window are O_V(r a^(c r)). Finally this one-sided average changes the sampled ideal sign on [0,V] by only O_V(1) total: for a shift h within the padded window only O_V(h) start indices cross one of its finitely many sign changes, and the geometric kernel has a finite first moment. This proves the carry estimate without a separate smoothing assumption.

The result supplies a quantitative necessary test on a putative near-short pinned word, but no existence or nonexistence theorem for the pinned phase.

Archive mechanisms: the [Pell phase-bank Fejér lower bound](https://github.com/eliottcassidy2000/math/blob/1a7838051810b4d823b07dfc654159dd9b56ae9e/research/nemenyi-pell-phase-bank-all-deficit-ratios.md) distinguishes loss before and after the actual geometric convolution; the [Markoff solution-sampled density ladder](https://github.com/eliottcassidy2000/math/blob/1a7838051810b4d823b07dfc654159dd9b56ae9e/research/markoff-delayed-plane-solution-sampling-and-entropy.md) is a concrete case where reweighting changes the power of a tail estimate; and the [24p/25 prime-knot hinge](https://github.com/eliottcassidy2000/math/blob/1a7838051810b4d823b07dfc654159dd9b56ae9e/05-knowledge/results/rh_24p25_weighted_prime_knots_archive_20261209.md) motivates tracking the actual moving knot rather than comparing fixed bins. These are methodological comparisons, not transfers of arithmetic conclusions.
