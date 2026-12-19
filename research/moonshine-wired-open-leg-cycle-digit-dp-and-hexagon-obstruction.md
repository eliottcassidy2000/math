# Sparse symmetric-tensor reads: the square is benign, the hexagon can couple digits

This continues [Euler's forest-wired cut formula](https://github.com/eliottcassidy2000/abstract-structures/blob/69da8ca0bf1debd768fa5a9b3b7386788e5991d9/research/euler-voa-forest-wired-polarization-smith.md) and [unrestricted chunk transport](https://github.com/eliottcassidy2000/math/blob/b018c57fe9d14b2ee18018de404ca1b42c4ee8d7/research/moonshine-general-open-leg-smith-via-chunk-transport.md). Name and leg margins remain fixed. Allowed name-to-leg assignments form a simple bipartite graph, and an allocation is a nonnegative integer flow on its edges. We compute the minimum p-valuation of the multinomial multiplier for one named symmetric tensor entry, not the VOA contractions of the [linked paper](https://arxiv.org/html/2612.27814v1).

## A literal square-versus-hexagon split

Tree edges outside a unique cycle are forced by their cut margins. On a four-cycle the variable part is a complete 2×2 support with fixed residual margins; the simultaneous-floor transport theorem applies to that residual matrix. Adding the forced trees changes each level by a constant, so one allocation still minimizes the loss at **every** digit level.

On the alternating six-cycle, take the edge flows around it to be
```
(0,1,0,2,3,2) + u (1,-1,1,-1,1,-1),    0<=u<=1.
```
Leg margins, pairing positions (0,1),(2,3),(4,5), are (1,2,5); name margins, pairing the alternate way, are (2,1,5). At p=2, the contributions to the multiplier valuation from floor levels 2 and 4 are respectively (0,1) when u=0 and (1,0) when u=1. All higher contributions vanish. Each level can individually have zero loss, but there is no single flow with both zero. In fact both multipliers are 10, so the exact binary Smith loss is one. The square cannot already contain this obstruction, since complete residual 2×2 transport minimizes simultaneously. The hexagon is therefore the smallest cyclic support that can couple prime-digit optima in this model. This is a concrete new square/hexagon comparison, not an identification with all distinct-prime base-change hexagons.

## Exact digit program for any unicyclic wired component

Peel the tree edges by their forced margins. On a single alternating cycle, any two flows differ by an integer multiple of its signed cycle. After shifting the parameter, all feasible flows are x_e+sigma_e u for 0<=u<=M; sigma_e alternates +1,-1. If the interval is empty the read is absent. Minimizing the multiplier valuation is equivalent, by Legendre and the fixed total flow, to minimizing the sum of the base-p digit sums of all variable cell flows.

Process u from low digits to high. For a digit position j and its candidate digit d, with c_e the carry from the preceding position, output the remainder of x_(e,j)+sigma_e d+c_e mod p and advance the carry by the corresponding floor quotient. Also process M-u as one extra, unscored subtraction; its final carry must vanish to enforce u<=M. Use enough positions that p^J exceeds max_e x_e+M and require all final carries to be zero. The total visited cost is the sum of the actual output digits, and every allowable u appears in the program; minimizing over the next digit therefore computes the exact loss.

There is a small state space despite the number of wires. After j digits, with a=u mod p^j, the carry on edge e is
```
floor(((x_e mod p^j)+sigma_e a)/p^j).
```
As a varies, each carry changes at one threshold, including the extra bound carry. Thus there are at most s+2 joint states at a level for a cycle of s edges. From a fixed state the next carry vector likewise changes at at most s+1 digit thresholds. On each constant-next-state interval the total cost of the scored output digits is constant, because the slope is sum_e sigma_e=0. So one representative per interval suffices, even for large p; a direct implementation uses O(s³ log_p(max_e x_e+M+2)) elementary arithmetic operations, with fixed forest contributions added separately. Connected components with distinct cycles that do not share a component can be solved independently. No such one-parameter claim is made for higher cycle rank.

Archive connections: [the tetrahedral mixed face](https://github.com/eliottcassidy2000/math/blob/1f8ead5a03b283ab72998cac84f6ef9d7fec319a/research/moonshine-open-leg-polarization-carry-law.md) keeps a coefficient invisible to every proper marked identification; [the ramified Y555 Smith ledger](https://github.com/eliottcassidy2000/math/blob/d285dfc6bc38a40a03701e1caf0a87dbaacc7306/research/y555-ramified-return-full-six-slot-smith-law.md) keeps valuation slots after a return; [the odd-shore phase closure](https://github.com/eliottcassidy2000/math/blob/a7d5f8d709e928285aebe2d0623a4a395fa73356/research/erdos600-1033-odd-shore-two-port-exact-phase-gluing.md) gives another exact use of one common cycle cut rather than separately optimal local choices.
