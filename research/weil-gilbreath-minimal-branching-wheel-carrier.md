# The smallest prime-compatible branching carrier has four addresses and span four

The [two return tiles](https://github.com/eliottcassidy2000/math/blob/1a3755526848d687c1378fb819140246201089c0/research/weil-gilbreath-two-return-tiles-survive-every-finite-odd-wheel.md) use the integer position carrier {0,1,3,4}. Keeping the two decision states, not just words returning to one initial state, gives exactly 2^m legal sign paths of length 4m from a decision state. This improves the Fibonacci lower bound for the synchronized odd-wheel language. The carrier is minimal in both cardinality and span among admissible recurrent branching integer carriers.

The model is (x,y)→(x+y,y+σ), σ∈{−1,+1}; a carrier is a finite set of allowed integer positions x. For prime compatibility, require the recurrently visited position set to omit a residue at every odd prime. This is a condition on this lifted carrier, not a classification of all Gilbreath moduli or all prime blocks.

## Minimality by mandatory turning plateaus

In a nonconstant recurrent component, let l<h be the least and greatest position used. Take a closed walk through both (it exists by strong connectivity). On first entering h from a smaller position, the incoming velocity is positive. The very next velocity can differ by only one and cannot be positive, so the incoming velocity is +1 and the next one is 0. Hence h−1 is visited. Similarly l+1 is visited. If h−l=1, the only recurrent motion is the deterministic four-cycle on the two positions: arrival must be followed by a zero velocity and then leave in the opposite direction. If h−l=2, the three mandatory positions cover every class mod 3. Span three forces all four consecutive positions, still impossible mod 3. For any span ≥3 the four mandatory positions are distinct. Thus four positions and span four are both necessary. The set {0,1,3,4} attains both and is the only possible carrier attaining both, up to translation. After shifting it by −2, its elements are units at every odd prime.

## Sharp count on the minimal carrier

Use decision states A=(0,1), B=(4,−1). The complete recurrent paths between decisions are:

| Start | Stay after four steps | Switch after four steps |
|---|---|---|
| A | `--++` | `+---` |
| B | `++--` | `-+++` |

For instance switching from A visits (1,2),(3,1),(4,0),B. Staying visits (1,0),(1,−1),(0,0),A. The B cases follow from (x,y)→(4−x,−y). Exhaustiveness follows by checking which of x+y+y±1 lies in the carrier, or directly following each first sign through the table. The two choices have different first signs at each decision and every forced path returns to a decision after four steps. Hence there are exactly 2^m length-4m paths starting at A on this carrier (2^(m−1) ending at A for m≥1). No claim is made that 2^(1/4) is the full entropy of a larger carrier or of the intersection of all finite wheels.

The positive integer lift from the preceding construction still works. Take physical change magnitudes b_i alternating 1,1+Q, starting at an even step. Fix a baseline L=10Q and assign actual half-gaps L+(1+Q) at A and L−(1+Q) at B. A stay has signed sum zero in each parity. The A→B word has even signed sum zero and odd signed sum −2, hence changes the actual half-gap by −2(1+Q); B→A changes it by +2(1+Q). Thus all decisions match the same physical lift under arbitrary choices; intermediate gaps stay positive. Modulo Q the normalized x,y follow the carrier, and candidate primes can start at P₀≡−4 mod Q, odd. They all pass the Q-wheel; the following absolute-difference row is identically Q>0. The earlier admissibility and CRT guarding argument gives conditional realization via Dickson for any finite choice string, not an unconditional prime theorem.

This is the same kind of distinction as in the [four-root adaptive read](https://github.com/eliottcassidy2000/absolute-shtuka/blob/92dc76ca93cdf5a70cc152abbc83e92277ef52c5/sources/project03-geometric-quartet-exact-feedback-one-error-frontier.md): retaining a small decision-state label can be stronger than working only with returns to a single reference state. Here the label is one of two velocities/handoffs, not a parity witness for a root bank. The minimal-carrier claim concerns the integer lift, not the number of samples in that unrelated result.
