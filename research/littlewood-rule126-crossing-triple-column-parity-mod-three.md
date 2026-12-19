# Crossing-triple column parity is exactly a mod-three stripe

For the public one-cell Rule 126 orbit, take the block [2^(m+1),2^(m+2)−1] and column x=2^m+s, 0≤s<2^m. Let F_m(s) count its live equally spaced triples crossing into this block, as in [the six-dimensional column reader](https://github.com/eliottcassidy2000/math/blob/4c5bc018884eb5f88f473d11fac6162651ddc310/research/rule126-crossing-column-six-dimensional-minimal-linear-reader.md). Then
```
F_m(s) is even  iff  s is 1 mod 3.
```
There are exactly (2^m−(−1)^m)/3 such columns, including zero at width one. In physical column numbers the even-count stripe is x≡2 mod 3 when m is even and x≡0 mod 3 when m is odd. The parity reader has dimension 2 over F₂, despite the exact rational count requiring dimension 6.

## Binary quotient of the six-coordinate reader

Keep the source notation T_0,T_1, initial row e_1 and output F. Define the following six-by-two matrix L by rows:
```
(1,0), (0,1), (1,1), (0,1), (1,0), (0,1).
```
Reduce modulo 2. Direct multiplication verifies
```
T_b L = L M_b,
M_0 = [0 1; 1 0],    M_1 = [1 1; 0 1],
F = L (1,1)^T,       e_1 L = (1,0).
```
This is an all-word factor, not a least-square fit to the finite counts. Minimality follows already from the prefix/suffix masks epsilon and 1: the 2×2 Hankel matrix has entries F(epsilon)=1, F(1)=2, F(11)=3, so its determinant is 1 modulo 2. Here the argument of F is the bit word, not its value as a variable-width integer.

Label the three nonzero row states (1,0),(0,1),(1,1) by 0,1,2 respectively. Appending b acts by z→1+b−z modulo 3. The output is even exactly at state 2. For low bits b_0 through b_(m−1), the final state is
```
(−1)^(m−1) * (s + (m mod 2))  modulo 3,
```
since 2^j≡(−1)^j modulo 3. For both parities of m this equals 2 precisely at s≡1. Counting that residue in [0,2^m) gives the stated dyadic total. The matrix identities and all 65,535 offset words through m=15 were replayed independently of the source's finite-window comparison.

The ternary stripe appears after reducing an integer count in characteristic 2; it does not come from replacing the local Rule 126 update by arithmetic modulo 3. It also concerns only column-parity counts, not a column-preserving version of [the colored-strip bijection](https://github.com/eliottcassidy2000/math/blob/a840e9a6bacf6eba5899a592128e11808d8aabca/research/cauchy-rule126-reversible-colored-strip-bijection.md), the Rule 30 center, or actual prime-gap behavior.
