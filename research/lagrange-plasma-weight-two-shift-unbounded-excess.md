# Two binary ones suffice for unbounded post-split Collatz macro survival

This answers the sparse-shift question after [the weight-one horizon](https://github.com/eliottcassidy2000/math/blob/40b0048fbc3f357ad475c51d66e91b8ddbdb7310/research/lagrange-plasma-weight-one-shift-exact-horizon.md) and [Heraclitus's exact closing-bit clock](https://github.com/eliottcassidy2000/each-problem/commit/c3b0a9d5af3e0a85081381b30a3626079e2501a8). Compare plus macro starts X=9^(−M), Y=9^(−M−h), with 101 and 110 intercepts 7 and 5. A closed pair ends with both endpoints odd in the numerator parity sense.

**Theorem.** For each odd u≡3 or5 mod8 and each K>=1, infinitely many m produce a shift h=u·2^(3m+1) admitting a pair with exactly m+1 common initial blocks and at least K further **closed** blocks. In particular u=3 and u=5 both give weight-two shifts with unbounded excess beyond the forced common prefix. Thus no bound on that excess can depend only on binary weight. This does not give one fixed shift with infinite survival.

## Proof
Put j=3m+1, A=9^h, B_j=(9^(2^j)−1)/2^(j+3). The recurrence B_(j+1)=B_j+2^(j+2)B_j² proves convergence to a unit B_* in Z₂, with B_*≡5 mod8. For m>=K, (A−1)/2^(j+3)≡u B_* mod8^K, by the binomial expansion and stabilization. Also A≡1 mod 2·8^K.

Choose the common prefix of L=m+1 copies of 101. It is realizable by one exponent lane for Y, and also for X because A−1 is divisible by 8^L. The affine prefix carry is C=7(9^L−8^L). At its end, in coordinates X_L=A Y_L+D, we have
    D=(1−A)C/8^L ≡ −14 u B_*·9^(m+1) mod 2·8^K.
The powers of 9 fill 1+8Z modulo 8^K. Hence as m ranges over a single period of length 8^(K−1), this D ranges bijectively over one residue class modulo 16, among residues modulo 2·8^K. For u≡3 it is 14 mod16 and contains −2; for u≡5 it is 2 mod16 and contains +2. Pick the unique residue m giving the specified target, then take m>=K in it.

If D≡−2, the next pair is (101,110), with intercept difference +2. If D≡+2 the next pair is (110,101), with difference −2. In either case the recurrence D'=(9D+c_X−A c_Y)/8 preserves the target ±2 modulo the next lowered precision. Choose Y's continuation to be the indicated constant tail, which fixes a compatible exponent lane. The first tail macro is a real split, all K pairs pass, and the final D is even. The endpoint parity bit of Y can be set via a further exponent lift, giving both odd endpoints. No assertion that the literal D equals its modular target is used.

Example m classes modulo 8^(K−1), as K=2,3,4,5,6:
    u=3: 7,31,415,1439,21919
    u=5: 2,26,282,1818,14106.
The constructor computes B_* by finite squaring modulo 8^K and solves one cyclic order problem; fixing K before increasing m is essential.

## Random reading and archive draws
- [Plasma inverse frequencies, lines 1–50](https://github.com/plasma-ai/collatz/blob/356812b5f350b4c518d42897b2b8d17495ff7754/paper/parts/p04_backward_tree/inverse_frequencies.tex#L1-L50) uses physical common endpoints and durations simultaneously. Our two tapes share parity constraints but are not shown to share endpoints. In particular the modular ±2 lock is not a frequency collision in the Plasma theorem.
- [Four-lap signed clock](https://github.com/eliottcassidy2000/math/blob/7aa86d85a019c1b5744e217af7c38e608234b470/05-knowledge/results/session168_computational_structures_20261103/clocks/NOTE.md) separates fixed-level return from growth of the carrier. Its four-lap ceiling does not transfer: two shift bits suffice for unbounded post-split depth.
- [Honeycomb return laws](https://github.com/eliottcassidy2000/math/blob/7aa86d85a019c1b5744e217af7c38e608234b470/05-knowledge/results/session167_recurring_structures_20261103/honeycomb/NOTE.md) distinguishes returning in a quotient from returning physically. Here the stable intercept is a shrinking modular claim, not a real lock.
- [Contextual Collatz memory](https://github.com/eliottcassidy2000/math/blob/7aa86d85a019c1b5744e217af7c38e608234b470/05-knowledge/results/session172_memory_dynamics_20261103/collatz/NOTE.md) separates finite itinerary realization from arithmetic height, exactly the limitation of the construction here.

Open: a fixed positive integer h with infinite shared survivor, quantitative post-split growth in the *positions* of its ones, and the ordinary Collatz target.
