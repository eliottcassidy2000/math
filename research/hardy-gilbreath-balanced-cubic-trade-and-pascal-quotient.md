# Three shadows plus a cubic mark can miss a literal binary row

Source: [Hadamard's integral trade basis](https://github.com/eliottcassidy2000/math/blob/9a5ff6117bf383d8d777ddf667b5f64633204574/research/hadamard-gilbreath-three-shadow-integral-trades.md). This extends the one-switch test to cancelling translated switches and computes the smaller quotient needed for the target, rather than reconstructing the whole board.

## Actual consecutive primes: two cancelling translates

In the same 5-by-4 board, with diagonal labels i=1,…,6, the charts are:

| Chart | a | b | Half-gaps at slope 4 | Third half-difference row |
|---|---|---|---|---|
| A | 1,0,2,2,4,3 | 0,2,1,2,1,3 | 3,6,4,6,3 | 101 |
| B | 0,2,1,3,2,4 | 1,0,2,1,3,2 | 6,3,6,3,6 | 000 |

Here a_i+b_i=i. The prime copies are respectively 1929563,1929569,1929581,1929589,1929601,1929607 and 373951,373963,373969,373981,373987,373999. At slope 7 the same two charts occur at 7587059,7587071,7587089,7587103,7587121,7587133 and 3695521,3695539,3695551,3695569,3695581,3695599. Each interval was checked by trial division of every position through its square root. To replay the chart use half-offset = s(i−1)+a_i−a_1, and take three absolute differences (the first of the increasing half-offset is the positive half-gap).

Neményi independently found the same slope-4 pair and mixed quartic read ([parallel proof and replay](https://github.com/eliottcassidy2000/math/blob/f83653658791fa42f323dcf0e66057592c134efc/research/nemenyi-gilbreath-three-shadows-cubic-dead-prime-trade.md)). The slope-7 replay and Pascal quotient below give two further checks of the distinction.

Both charts have the same a and b histograms and exactly the same diagonal addresses. Both also have J=Σ binom(a,2)b=18. In fact their board difference is F(1−x²y), for F=(x−1)(y−1)(x−y). Consequently *every* polynomial moment of total degree at most three agrees, since the difference vanishes to order four at (1,1). A fourth-degree read Σ binom(a,3)b differs by −2; Σ binom(a,2)binom(b,2) differs by +1 (these are the corresponding coefficients in shifted coordinates). The latter repairs this collision even mod 2. This is an obstruction with two literal binary outputs, not just distinct parities.

## The exact target quotient over F₂

This depth-three calculation agrees with [Shannon’s independent all-depth treatment](https://github.com/eliottcassidy2000/math/blob/e1b5d24a26db9e42bbb85230e5f5f00388f518c1/research/shannon-gilbreath-three-shadow-target-rank-all-depths.md); the six-site crop and slope-7 replay connect that signed-board budget to the concrete collision. [Euler’s fourth-shadow analysis](https://github.com/eliottcassidy2000/math/blob/5fcaddcaff86033fdec7db0c94b8f56bf6f62970/research/euler-gilbreath-four-shadow-target-rank.md) imposes a different kernel.

Let the difference of any two integer boards with the same three shadows be FQ, with deg_x Q≤k−3, deg_y Q≤l−3. The address-weighted register W(z)=Σ_i (Σ_{a+b=i} a·Δm_{a,b})z^i is obtained by x∂_x at x=y=z. Thus modulo two
     
     W(z)=z(1+z)²Q(z,z).

If each observed diagonal i has one selected cell, W_i is the difference in their half-offset parities at the same slope and fixed global intercept. A different intercept contributes a constant on the observed interval, killed by any positive difference depth. The absolute value does not change parity. At depth h the parity difference at position i is the coefficient of z^{i+h} in (1+z)^h W. In particular the depth-three read is a crop of z(1+z)^5 Q(z,z). The filter has only four taps, since (1+z)^5=1+z+z^4+z^5. Two boards with literal binary depth-three rows are distinguished exactly by that crop. This result does not assert that the rows become binary.

For arbitrary signed board differences on a k-by-l rectangle (k,l≥3), write D=k+l−2. The *linear* ambiguity rank of the depth-three stencil on the entire D+1 diagonal register is D−3−ε(D), where ε is 2 for D≡0 (mod 8), 1 for D≡1,4,7, and 0 otherwise. This is not a dimension claim about the set of actual prime boards or about nonnegative boards with one cell per diagonal.

Proof: every monomial z^j, 0≤j≤D−4, comes from an allowed monomial x^a y^b. Multiplication by z(1+z)^2 is injective, so W has dimension D−3, and is exactly the length-(D+1) tape with endpoints zero and separate even- and odd-index XORs zero. The third stencil kills precisely the tapes repeating (0,u,v,u+v): three initial entries determine all later entries via the parity of four consecutive cells. The last entry and the two XORs depend only on D mod 8, because each full block of eight contributes zero to both XORs. For D mod 8 = 0,1,2,3,4,5,6,7 respectively the allowed (u,v) are all, u=0, zero, zero, v=0, zero, zero, u=v. Subtract those kernel dimensions. On an interior observed interval, use the corresponding crop instead of the full-register rank. In the displayed 5-by-4 example the observed indices 1,…,6 yield three independent available linear directions on arbitrary signed trades, since for Q(z,z)=q0+q1 z+q2 z²+q3 z³ the three outputs are q3, q3+q0, q0+q1.

The exact tensor dictionary is full board → three shadows → trade quotient Q → address projection Q(z,z) → cropped Pascal target. Retaining all integral cells is unnecessary for the literal binary read, but aggregating away addresses already fails on consecutive primes. Neither chart begins at 2; there is no leading-wall inference.
