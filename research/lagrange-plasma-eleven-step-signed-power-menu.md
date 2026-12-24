# Eleven-step Collatz: signed power menu and a nonintegral reflection seam

Write T_s(x)=x/2 for even x and (3x+s)/2 for odd x, s=±1. Plasma's [eleven-step grammar](https://github.com/plasma-ai/collatz/blob/356812b5f350b4c518d42897b2b8d17495ff7754/wiki/theory/models_computation/burst_compression/L9959_bounded_run_macro_sourceful_prices/_proof.md#L13-L39) has P=2187, Q=2048 and two deposits a=2363, b=2491. Literal replay identifies 11110111000 and 11110110100, on plus residues 2031 and 1647 mod 2048. Reflection x↦−x preserves parity, interchanges the signed maps and negates the deposits, giving minus residues 17 and 401. Every word of K macros specifies exactly one residue modulo Q^K, by the bijective lift through the odd slope P. Distinct words specify different residues.

## No base supplies both signed menus

For a positive base strip its factors of two and call the odd part A. The strip may be applied to each power before invoking the grammar, so the relevant start is A^k. Plus words have initial residue 15 mod 32, and minus words 17 mod 32. On the plus side this requires A=15 mod 32 and odd k, since odd squares are 1 mod 8 and an odd power of an odd residue preserves its odd-generated mod-32 membership in the singleton class 15 (which has order two). Conversely any A=15 mod 32 supplies every finite plus word. Indeed A² generates 1+32Z modulo 2^(11K) by v₂(A²−1)=5, so its odd powers fill the target coset.

On the minus side the necessary and sufficient base and exponent classes for the full menu are:
```
A mod condition       eligible k               density of A among odd parts
17 mod 32             odd                       1/16
7 or 9 mod 16         2 mod 4                   1/4
3 or 5 mod 8          4 mod 8                   1/2
```
For odd k, v₂(A^k−1)=v₂(A−1). For even k the valuation is v₂(A−1)+v₂(A+1)+v₂(k)−1. Setting either to four gives precisely the listed alternatives. The first eligible power has valuation four against 1 in each case, and advancing k by 2, 4 or 8 respectively multiplies by an element generating 1+32Z. Thus each eligible progression fills 17 mod 32 at every higher precision. Each K-word then has exactly one exponent class mod 2^(11K−4), 2^(11K−3), 2^(11K−2), respectively. The plus period is 2^(11K−4). The natural density statement for all positive bases follows by summing geometric weights for marking the valuation of 2; each odd-part class has the same share at every valuation. Hence minus reaches every finite word for 13/16 of bases and plus for 1/16. No shared base supplies even one word on each rail, even at unrelated positive exponents. These are finite menus, not an ordinary exponent with an infinite word.

## Full complementary pairing has no integer translation

For arbitrary starts x on plus, y=x+D on minus, each macro pair updates D to (PD−C)/Q with C in {2a,a+b,2b}. The middle choice has two lifts (different macro letters), and each outer choice one. To survive K macro pairs an offset must equal
```
D = sum_(i<K) C_i Q^i/P^(i+1) mod Q^K.
```
The first unequal C at index i has 2-adic valuation 11i+7 or 11i+8 in the difference, which later digits cannot cancel. Hence the offset support has exactly 3^K classes with multiplicities products of 1,2,1, and the maximum 2^K is unique. The maximizing class is the all-middle lane:
```
139D = 4854 mod 2048^K.
```
It is equivalent to literal integer starts with complementary macro letters for K blocks, and all 2^K plus itineraries can be lifted by the residue bijection. For fixed integer D the maximal complementary depth is floor(v₂(139D−4854)/11). In particular empty depth for any integer D for which the first gate fails. The centered least-magnitude representatives for K=1,2,3,4 are 418, −814686, 741577122, 5189062070690. No integer D gives maximum ambiguity at every depth. Over rationals the exact complementary invariant D*=4854/139 does: the p=139 factor is permanently present on at least one strand if the other is integral. This contrasts with the three-step signed seam at D=12. General mixed pair survival, and both full Collatz questions, remain open.

Random Plasma draw: [rising blocks, lines 1–60](https://github.com/plasma-ai/collatz/blob/356812b5f350b4c518d42897b2b8d17495ff7754/paper/parts/p05_non_reaching_orbits/rising_blocks.tex#L1-L60) uses an irrational-score record rule and inclusion-minimal multiplier >3. Our >1 eleven-step tiles do not qualify as those blocks. Three random archive draws: [profile-invisible tape registers](https://github.com/eliottcassidy2000/math/blob/7aa86d85a019c1b5744e217af7c38e608234b470/05-knowledge/results/session168_computational_structures_20261103/turing/NOTE.md) keep an actual hidden state; [tournament cell spaces](https://github.com/eliottcassidy2000/math/blob/7aa86d85a019c1b5744e217af7c38e608234b470/05-knowledge/results/session170_holonomy_homotopy_20261103/metagraph_topology/NOTE.md) distinguish bit complement from the chosen quotient; [contextual recoverability](https://github.com/eliottcassidy2000/math/blob/7aa86d85a019c1b5744e217af7c38e608234b470/05-knowledge/results/session171_knots_information_20261103/synthesis/NOTE.md) suggests an extra context to separate residue ties. None establishes a topology or an entropy theorem for these Collatz tiles. [Kaczynski’s signed repunit pairing](https://github.com/eliottcassidy2000/each-problem/commit/46719ef3966e6c56925ead4810af5e5ae8007502) supplies the comparison: actual endpoint compatibility needs more than matching the two signed symbolic labels.
