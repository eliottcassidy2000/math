# A single stationary odometer realizes the sharp marginal obstruction

[Euler's all-even-moment threshold](https://github.com/eliottcassidy2000/abstract-structures/blob/7b533ceca1a779cd2feed8bf556880563b6a8802/abstract-concepts/gilbreath-all-even-moment-sharp-color-marginals.md) gives different finite tape constructions at different lengths. A nested binary field tower produces **one stationary bi-infinite color process** for each r≥2: every set of ≤4r−1 colors is jointly fair, yet the 2r-th alternating-gap moment is of order L^(r+1) along an unbounded sequence of window lengths. For r=2 the same process has cubic fourth moment at all large lengths, up to absolute constants. Stationary here does not mean ergodic or mixing.

## Translate integer addresses into a binary field tower

Fix nested fields F_(2^(2^q)), q=0,1,2,…, in an algebraic closure of F₂ and an ordered F₂-basis (v_j) of their union so that the first 2^q vectors span the q-th field. Let T be Haar-uniform in the 2-adic integers. Define the relative label u_i for i∈Z by taking the bitwise XOR of T+i and T and using its digits as coefficients of v_j. Almost surely for all fixed integers i the addition changes finitely many bits (an infinite carry or borrow has Haar measure zero), so these are elements of the tower. They are distinct and obey the exact re-rooting identity
```
u_(i+s)(T) = u_i(T+s) + u_s(T).
```

Choose independent random F₂-linear functionals A_1,…,A_(r−1) on the union by choosing independent fair bits for their values on the ordered basis. Independently choose a fair bit B. Form
```
U_i = (−1)^[B + Σ_(j=1)^(r−1) A_j(u_i^(2j−1))].
```
This is the finite-field odd-power construction with Haar addresses in place of a finite block. Full finite-dimensional stationarity follows from its sign-product moments. For an odd selection the moment is zero. For an even selection its conditional moment, given the addresses, is the indicator that every odd power sum through 2r−3 vanishes. In characteristic two that condition is equivalent to vanishing of **all** power sums through 2r−3 (even powers by squaring, constant because the size is even). The binomial theorem makes this condition invariant under translating all labels by a common field element; translation is invertible. The re-rooting identity and Haar invariance therefore preserve every sign-product moment. This proves stationarity without assuming any distribution of carries along the real integer axis.

For a nonempty even selection of size ≤2r−2, the same simultaneous vanishing is impossible by the Vandermonde argument from the finite-field construction. Thus U is (2r−1)-wise fair.

## Integrate to a stationary color process

Interleave U with an independent stationary iid fair connector tape V. Randomize which of the two parities receives U, by a fair global phase; the result Z is stationary and invariant under global sign flip (use the independent B and connector symmetry). Define colors by c_(i+1)=(-1)^i c_i Z_i, with an independent fair c_0, running in both directions. The tape (-1)^i Z_i is stationary because shifting by one negates the whole shifted Z tape, which leaves its law unchanged. When re-rooting the colors, the new initial color is still fair conditional on the entire Z tape and global phase; hence the colors are also stationary.

For an even test of at most 4r−2 colors, pair its sorted sites into disjoint gap intervals. If a connector occurs, its independent fair sign kills the product; otherwise every nonempty interval is a single U edge. Independence on at most 2r−1 such labels kills it. Odd tests are killed by the initial color. This proves the promised (4r−1)-wise fairness at arbitrary sites.

## Coherence on a dyadic range

Let d=2^q, so low d address bits span F_(2^d). A window of 2^(d−1) consecutive U labels beginning at the origin stays in one address block of width 2^d with probability at least 1/2 over T, and all of its relative labels then lie in that field. Every A_j vanishes on that field simultaneously with probability 2^(-(r−1)d), independently of T. On this event all U labels in that window share one sign. For an alternating gap block of comparable length with that U window, use independent centered connectors and conditional Jensen: the 2r-th moment is at least a constant times 2^(2rd)·2^(-(r−1)d)=2^((r+1)d). Either global parity has a window of this order; one may use just one phase for the lower bound. Stationarity gives the same estimate at each sliding start. The matching upper bound is Euler's finite marginal argument and holds for every window.

For r=2 the only power used is linear; any first d basis vectors span a d-dimensional subspace, and no subfield condition is needed. The same argument then works at *every* dyadic d-bit scale (all d≥1), and at intervening lengths by choosing a containing dyadic block at most four times the number of U sites. Hence the fourth moment is Θ(L³) for all sufficiently large L in one stationary seven-wise fair model.

Archive parallels: the [first-42 arithmetic address atlas](https://github.com/eliottcassidy2000/numerology/blob/93459e994f53118c239bdb30b0af70b6f9e309f7/first-42/README.md) distinguishes binary carries from the separate Zeckendorf address; the [binary affine Pascal trace](https://github.com/eliottcassidy2000/math/blob/5918673ceba1d9dd3ae5014bb8ff73164291841f/research/gilbreath-reflected-pascal-affine-matroid-trace.md) uses affine rank to suppress small XOR tests; the [paired Mellin endpoint frequency gain](https://github.com/eliottcassidy2000/math/blob/554af7ca88a343aa1b0a099438553c9d9e0afefb/research/hardy-littlewood-inverse-paired-endpoint-frequency-gain.md) is a distinct setting where shifting both endpoints has to carry its marked sign. The construction does not model consecutive primes or establish an arithmetic moment bound.
