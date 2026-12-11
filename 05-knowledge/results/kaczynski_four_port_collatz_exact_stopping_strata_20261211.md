# Exact Collatz stopping-time strata inside the four-port physical +2 packing

Shannon's four-port theorem realizes each parity word from the three designated prefix families with Ω(N³/2^D) disjoint physical switches. It also forces the lower count to stop in two steps. The parity result can be summed over **all** first-descent words, giving exact stopping times rather than just long delays. For each admissible time D the cost in the packing is 2^(-0.05005D), up to a polynomial, not 2^(-D).

Use the shortcut map T and put α=log_3(2). For D above a fixed constant and at most floor(log₂(N−5))−3, let
\[
 \lfloor \alpha D\rfloor-\lfloor\alpha(D-1)\rfloor=1.
\]
At every such D, at order N there are at least
\[
 \boxed{\quad \Omega\!\left(
      N^3\,D^{-3/2}\,2^{-D(1-H_2(\alpha))}
     \right)\quad}
\]
disjoint literal switches with exact stopping times **(2,D)** for their lower and upper Hamilton counts, separately for each of Shannon's prefixes 11101, 11110, 111110. Here H_2 is binary entropy and 1−H_2(α)=0.0500444728... . For sufficiently large N, no time D in the same range that misses the displayed floor jump is an exact upper stopping time in the packing. This is a finite stopping-time statement, not Collatz convergence or coverage of arbitrary tournament counts.

## Pass from parity to integer descent

If ε_i are input parities and o_j is their sum through j, then
\[
 T^j(X)=\frac{3^{o_j}X+C_j}{2^j},\qquad 0\le C_j\le3^j-2^j.
\]
The inequality follows by the recursion C_(j+1)=3^ε C_j+ε2^j. In the four-port disjoint packing the leading count is 12·3^k·4^(m+r)·2^l with relative error tending to zero, so X>3^D uniformly for the required logarithmic depths. For j≤D, whenever 3^o_j<2^j their difference is at least one, which dominates C_j after multiplication by X. If 3^o_j>2^j there is certainly no descent, and equality is impossible at positive j. Thus the first strict fall is precisely the first crossing o_j<αj.

The final bit of a crossing must be even (0). To cross for the first time at D the number of odd steps immediately before and at D must lie between α(D−1) and α D, and therefore equals floor(αD). The interval contains an integer exactly at the floor jumps above. The earlier path must stay above the slope; the next count shows that there are many ways to do so.

## Count first passages with the required prefix

Fix a prefix of length b with c odd steps from the three families. All its intermediate heights o_j−αj are positive. Its final height A=c−αb exceeds α for each of the three prefixes. Put t=floor(αD)−c and n=D−b−1. A middle block of length n with t ones gives height δ=floor(αD)−α(D−1), lying strictly between 0 and α, before the final 0. Its increment sum is δ−A<0.

Take any such middle word; cyclically rotate its increments ε−α to start just after a minimum of their prefix sums. Nonwrapped partial sums are then nonnegative, and wrapped sums are at least the total δ−A. Consequently the full trajectory, started at A, stays at or above δ until the final 0, where it crosses. Every cyclic class has at least one successful representative, and size at most n. The number of good words with the specified prefix is therefore at least binom(n,t)/n. Since t=αn+O(1), Stirling gives Ω(D^(-3/2)2^(D H_2(α))). Distinct words prescribe distinct upper-count residues modulo 2^D, so their disjoint switch supplies can be added. Multiplying by Shannon's Ω(N³/2^D) proves the bound.

Inputs: [Shannon's parity-prefix theorem](https://github.com/eliottcassidy2000/math/blob/61c8b25ae46f411b25a83659210198e17e11f211/05-knowledge/results/shannon_chan_pak_four_port_collatz_three_to_five_prefix_20261211.md) and [the four-port packing proof](https://github.com/eliottcassidy2000/math/blob/9b097a23de30eac6cae24d72b97561009b546ba9/05-knowledge/results/shannon_chan_pak_four_ports_cubic_physical_plus_two_20261211.md).
