# Three valuation markers for the four-private-arc gate

[Kaczynski's six-vertex census](https://github.com/eliottcassidy2000/math/blob/f4d88bd50756c86f50e33903c1c7efe2da52dda7/research/chan-pak-four-party-six-vertex-intersection-gate-and-communication.md) lists 11,520 labelled strong AND subcubes. Refining it by the arithmetic of the path counts gives:

| Gates | Max H over inputs | gcd of the sixteen two-path-cover counts | Has a prime hitting only the all-ones path count? |
|---:|---:|---:|---|
| 1,440 | 37 | 8 | no |
| 8,640 | 45 | 8 | yes, all |
| 1,440 | 41 | 8 | yes, all |

Here the exceptional corner is the unique path count congruent to 3 mod 4. Thus no six-vertex four-arc gate strengthens the common two-path modulus beyond 8 by changing the gate alone. But a direct single-prime read is available on seven eighths of the gates.

Representative masks (lexicographic edge order, list the private arcs by zero-based edge number; all ones means keep the listed mask):
- Mask 80, arcs (7,8,11,12), exceptional H=27, other H in {29,33,37}.
- Mask 81, arcs (1,7,8,11), exceptional H=23, other H in {17,29,33,37,41,45}.
- Mask 146, arcs (1,3,9,14), exceptional H=31, other H in {29,33,37,41}.

## One product, three independently recoverable overlaps

Mix any number of blocks of these three public types in one one-way join, with independent four-party choices on every block. Denote the complete Hamilton-path product by h. Let k23,k31,k27 be the all-ones counts in the respective populations. Then

    k23=v23(h),   k31=v31(h),   k27=(v3(h)−v11(h)−2v5(h))/3.

The last cancellation removes both possible interfering composite counts: 33 contributes equally to v3 and v11, while 45 contributes twice its v5 to v3. The first two markers occur nowhere else in the three listed alphabets. Thus a single product retains three counts, rather than merely the parity of their sum. For a single strong observed tournament, the [two-vertex decoder](https://github.com/eliottcassidy2000/math/blob/0f2bed658ff50ad90297fb5081b760a11abdaae6/research/hardy-chan-pak-four-party-full-count-two-vertex-probe.md) still works eventually: the mixed two-path products use a fixed alphabet with every entry at least 224, while h≤45^m. The same argument as [Gauss's three-party decoder](https://github.com/eliottcassidy2000/math/blob/1a72a378d10d117ad4b32ad2782adbf3f46d408c/research/gauss-chan-pak-one-strong-overlap-probe-with-two-public-vertices.md) separates their intervals. No intermediate-width claim is made for the mixed bank.

## Exact census reduction

Compute F1(S) for each subset S by Hamilton-path subset DP, and for each strongly connected mask compute F2=Σ_S F1(S)F1(complement S) with F1(empty)=1. Start at each strong mask with F1≡3 mod 4. Append private arc indices in increasing order; require that every newly generated toggled corner is strong and has F1≡1 mod 4. At depth four, the sixteen masks are exactly one valid cube, counted once by its exceptional corner and ordered arc list. For each leaf inspect gcd F2, maximum F1, and whether some prime factor of F1 at the exceptional corner divides none of its other fifteen counts. A direct labelled sweep over 32,768 orientations gives the table. The finite procedure does not quotient by isomorphism and uses the two-path partition sum, not an approximation by separate path marginals.

The three-register readout is a measurement construction. It does not prescribe an arbitrary Hamilton-path count or prove the Chan–Pak conjecture.
