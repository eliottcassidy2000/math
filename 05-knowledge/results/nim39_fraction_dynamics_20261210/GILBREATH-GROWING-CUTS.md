# What the Sierpiński switches can force on a prime cut

**OPEN.** Neither Gilbreath's conjecture nor the stronger $x\ge3t$ staircase follows. There is progress in three places. The new prime argument moves the obstruction for **even** divisors far beyond $\log\log N$. The path argument bounds the growth of errors in a sparse binary prediction. The counterexample shows why even large numbers of mismatch and gcd witnesses can miss a winner.

Take $p_0=3,p_1=5,\ldots$, $g_i=(p_{i+1}-p_i)/2$ and $A(t,i)=D^t g_i$ for $Dv_i=|v_{i+1}-v_i|$. A cut consists of all entries supported in a given block of top gaps. The red wall is safe iff $A(t,0)\le1$ for all $t$, by [the initial 2 calculation](GILBREATH-BOUNDARY-FRONT.md). Height three is a raw six. A global maximum $h$ survives $L-1$ more steps only on a cut of length $L$ in $\{0,h\}$ containing at least one $h$. On this strip the normalized evolution is exactly Rule 90, in coordinates where adjacent bits are XORed. The converse also requires that the chosen Pascal read be nonzero.

## From the analytic window to the missing prime statement

| Status | What is forced | Boundary |
|---|---|---|
| PROVED with cited analytic inputs | [Primitive cuts](GILBREATH-ARITHMETIC-TURNS.md) in every block of width at least $N^{17/30+\epsilon}$ through $c_\epsilon\log\log N$. | This is the existing all-divisor range. |
| PROVED with cited analytic inputs | [Both parities](GILBREATH-DEEP-MARKERS.md) in every such cut through $\exp(c_\epsilon\log N/\log\log N)$. Almost all sources admit width $N^{2/15+\epsilon}$. On every linear-width block the gcd is odd and at most $N^{2/15+\epsilon}$. | An odd multiple can carry either parity. |
| PROVED with cited analytic inputs | [Moving means](GILBREATH-DEEP-EXTENSION.md) bound a common divisor by $N^{o(1)}$ at dyadic depths $d=\exp(o(\log N/\log\log N))$ when the common predecessor residue is odd. | A positive even predecessor residue permits changing means. |
| PROVED with explicit hypotheses | [Sparse peaks](GILBREATH-NIM-ENTROPY.md) force these changing signs into a single periodic template with flips at odd quotients. At large enough divisor relative to the explicit modulus budget, both phases must occur. | The separation and contrast hypotheses matter. |
| REFUTED for synthetic tapes | [Growing wheels](GILBREATH-DYNAMIC-BREAKS.md) can have linearly many mismatches at each short shift, primitive wide cuts through depth of order $N^{19/40}$, and a large final wall height. | The examples are not consecutive primes. |

All exponents here use the first $N$ half-gaps, sufficiently large $N$ and fixed sufficiently small $\epsilon>0$. The analytical work uses [Ford's Hurwitz estimate](https://www.ford126.web.illinois.edu/wwwpapers/zetabd.pdf#page=1) and [Chen, Gupta and Li, Theorem 1.2, v2](https://arxiv.org/pdf/2507.08296v2#page=3), a preprint. The mechanism is to average character contributions over products of primes $3\bmod4$ and select a single modulus whose quarter-interval bias survives arbitrary centering. This lets one test periodic pieces without presuming a mean of zero.

**An explicit prime target.** In the [maximum cut reduction](GILBREATH-MAXIMUM-CUTS.md) it suffices to bound $h^{1/5}L_h\le N^{17/30+o(1)}$ on the first rows of maxima $h\ge3$ reached before $N^{99/100}$, for eventual wall safety. Here $L_h$ is the longest marked strip. An effective initial range would still be needed. The new estimates do not reach those depths. Even at smaller depths a $\{0,3\}$ strip with crowded ancestors remains a problem. The [dyadic wall reduction](GILBREATH-DYADIC-WALL.md) explains why allowing temporary height two is worthwhile.

## Four readings of the same binary addresses

1. **The grid.** For a dyadic radius $R=2^k$ the $3^k$ carry-free pairs all lie in the Young staircase $x+y<R$. The remaining [circular cap](GAUSS-CARRY-STAIRCASE.md) first contributes to the comparison term modulo eight. Its one-carry rows are a translated clipped Pascal matrix. The proportion of the translated gasket retained tends to $0.574967\ldots$. These are sites of possible contributions. The actual signs are still needed.

   ![A tiled quarter disk at radii 31 and 32 and the clipped matrix](gauss-carry.png)

2. **The path.** Compare a word to a height-$H$ binary prediction with at most $s$ peaks per $d+1$ inputs. At an equal-bit comparison take the larger error bound. At an unequal one add them. To count paths of this recurrence, charge missed time by the [Nim weight of a dyadic address](GILBREATH-NIM-ENTROPY.md). A stronger encoding keeps every other direction switch on each contributing gasket. It gives [two ordered chains](GILBREATH-SWITCH-CHAINS.md) per peak. The unused bits form a third coordinate. [Prefix entropy](GILBREATH-PREFIX-ENTROPY.md) bounds each chain by $(1600/1431)^{1/3}(1060/169)^{k/3}$ with $k=\lceil\log_2(d+1)\rceil$. Thus amplification through depth $d$ is at most $\exp(O(s d^{0.883}))$. These paths count propagation of errors. They do not automatically count integer winner payments.

3. **Actual comparisons.** At a drop $h\to k$ with $h/2<k<h$, a new $k$ descended from the old maximum sees [at most two marks](GILBREATH-DYNAMIC-BREAKS.md) for its first $\tau$ unpaid moves if the preceding maximum lasted $\tau$ rows. This gives a sharp leading term $\tfrac12\log_2^2\tau$ for the number of turns, even at $4\to3$. It targets a genuine winner. It does not force that winner to pay.

4. **Erased decisions.** In the [synthetic SAT construction](GILBREATH-SAT-SWITCHES.md), switches preserve the whole Rule 90 board and every positive-depth integer row. At cap six exact counting is already #P-complete under polynomial-time Turing reductions, while decision first becomes NP-complete at eight. The [final comparison](GILBREATH-SAT-FIBERS.md) can recognize a satisfying assignment even when the whole final function on real inputs is fixed. This uses the incoming [excess-fiber law](../../../research/gilbreath_critical_escape_excess_fiber_profile_20261214.md). Keeping the comparison itself is essential. There is no inference of SAT hardness for consecutive prime gaps.

## Predictions and their boundaries

Before synchronization the working predictions were an empty carry-free cap at dyadic radii, a one-carry first layer, shared small constraints for SAT, and deeper prime cuts from whole-block comparisons. The cap statements hold with an exact converse for the first. SAT sharing works in the tied-switch model. The broader prime prediction holds for parity and selected divisors. The counterexample rules out inferring payment from the counts alone.

The [Big O Speedrun prime-gap prompt](https://bigospeedrun.com/other/prime-gaps) also led to a separate [finite-exact code for 39 admissible offsets of diameter 182](GILBREATH-39-182.md). There are 26 normalized words in 13 reflection pairs. Every supported full cut through depth 35 is primitive. Four ordinary Rule 90 bits and one higher bit distinguish all 26, which parity alone cannot do. This applies to any such packet of primes above 37, without asserting that all 39 can occur. The independently computed chain length 182 at $k=10$ measures a different object.

**Next decisive test.** For a strip entered by a drop $4\to3$, the immediately preceding alphabet on a linked block is $\{1,4\}$. A long predecessor plateau separates the runs of fours. At a dyadic entry time $d$ the [equal-sign pair estimate](GILBREATH-DEEP-EXTENSION.md) forces many fours in a wide block. Even if each run were a singleton, a spacing of at most $d$ is compatible with the reciprocal density $O(R(d)/d)$ allowed by the estimate. A useful improvement would count equal-sign pairs *in groups separated by short distances* or control the arrangement of their intervening runs.
