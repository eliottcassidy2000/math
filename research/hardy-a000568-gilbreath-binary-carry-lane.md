# A000568 sectors give exact Gilbreath XOR lanes, with a separate carry seed

This connects [the fixed-excess tournament polynomial](https://github.com/eliottcassidy2000/math/blob/f7a1995ad3836e5383453b2c37916fe3b99f3a8a/research/littlewood-a000568-fixed-excess-cycle-polynomial.md) and [the binary-lane Gilbreath/Rule 90 dictionary](https://github.com/eliottcassidy2000/math/blob/main/research/littlewood-gilbreath-depth122-binary-lane-exact-xor-and-gated-odd-lane.md). A000568 supplies a family of exact 2-adic sector polynomials and odd-unit denominators. Stripping those units and retaining a finite binary register gives a carry boundary. Taking absolute differences then gives Rule 90 on a specific, exactly known seed, rather than on the sector values themselves.

## Two different triangles from the same sector

Fix positive even excess d=n−c, with c≥2 even. Let P_d(c)=(c−1)!·2^(−c(c−2)/2)·U_c(c+d) be the polynomial for the c-cycle Burnside sector normalized as in Littlewood's note. Fix an odd positive common denominator L_d and let F=L_d P_d ∈ Z[X]. This is not the full tournament count at order n. Write D for nonnegative absolute adjacent differences and Δ for signed forward differences.

* **Untruncated:** The falling-factorial formula for P_d(c) is a positive combination of binom(c−1,j). Advancing c by two sends the difference of each binomial to 2 binom(c−1,j−1)+binom(c−1,j−2), so every forward difference is nonnegative. Thus D^tF(c+2i)=Δ^tF(c+2i), and the integer triangle vanishes after degree d/2−1. In addition, its tth signed row is divisible by 2^t t!: expand F(c+2i) in powers of i and use Δ^t i^j at i=0 equal to t! times a Stirling number, translating c to any starting site. Here there is no sign information to repair.

* **Finite binary register:** For k≥3 use the least nonnegative representatives x_i=F(c+2i) mod 2^k, and mark the downward steps w_i=1[x_(i+1)<x_i]. Let e=F'(c) mod 2. Then the entire second absolute-difference row is divisible by 4, and for every t≥2
      (D^t x)_i/4 mod 2 = e · (Δ^(t−1)w)_i mod 2.
  This is one normalized integer parity lane, not an assertion that higher binary digits evolve by XOR. In particular, the first observable bit in row two is a Boolean derivative of the carry/ordering mark, and later rows are its overlapping Pascal triangles.

## Why the carry seed is exact

The integers b_i=(x_(i+1)−x_i)/2 are constant modulo 4, because the signed second difference of F on stride two is divisible by 8 and reduction modulo 2^k preserves that statement. The common parity is e by expanding F(c+2)−F(c). Now (Dx)_i/2 = (−1)^(w_i)b_i. The difference of consecutive signed b's is zero modulo four before multiplying by these signs. After the signs are inserted it is still even, and divided by two it is odd exactly when the common b is odd and the sign changes. The outer absolute value has no effect modulo two. This proves D²x/4 has parity e·Δw. Divisibility by 4 persists, and any further absolute difference reduces to XOR modulo two, completing the claim.

## Exactly which tournament diagrams switch this lane on

The odd denominator multiplier L_d does not alter e. For an odd-length multiset H with h nonunit cycles, the coefficient of (c−1)⋯(c−h+1) in P_d is odd precisely when its lengths are distinct and pairwise coprime: a repeated odd length ≥3 pays at least one valuation unit even after the multiplicity factorial, and any other noncoprime edge pays ≥2. At even c, the derivative of the falling product is odd exactly for h=2,3,4. For h=1 the product is constant, and for h≥5 it contains at least two even factors before differentiation. Thus e is the parity of the number of **two-, three-, and four-loop coprime nonunit profiles of excess d**. The same gcd-rigid diagrams used for low tournament bits therefore decide whether this particular Gilbreath-style lane is active.

Example: at d=6, F(c)=2835P_6(c)=405+189(c−1)+1120(c−1)(c−2). Starting at c=2 and retaining five bits gives
      18,12,6,0,26,20,14,8,2.
The second absolute row starts 0,0,20,20,0,0,0; after division by four its parity is 0,0,1,1,0,0,0. These two adjacent ones bracket the upward wrap from 0 to 26. The odd derivative comes from the coprime nonunit pair (3,5). There is no corresponding nonzero parity seed from a change of sign in the untruncated polynomial triangle.

The general finite-register identity was independently replayed on 172,032 cells across integer test polynomials of degree at most five, strides starting at four even addresses and registers of three through ten bits. It isolates an exact bridge, not a common conjecture: prime gaps have not been shown to supply the same ordering seed, and a fixed-excess sector is not the binary expansion of the whole A000568 sequence.
