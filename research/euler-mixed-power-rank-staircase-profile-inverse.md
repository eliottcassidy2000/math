# The exponent profile is determined by the unlabeled mixed-power rank staircase

[Gauss's Smith staircase](./gauss-mixed-power-floor-board-exact-rank-staircase.md) gives the full-board rank
```
B(L)=∏_i (1+ceil(e_i/L)).
```
Here e_i≥1 are the lengths minus one of the local valuation chains. The *whole* staircase determines the multiset of those lengths, although its plateau alone sees only their number. This is a statement about abstract tensor-product threshold boards; it neither names any primes nor supplies any shortcut to construct such a board from its size.

The terminal height is 2^r, where r is the number of chains. The first L at that height is E=max e_i. When E≥2, comparison with the immediately preceding rank yields
```
B(E−1)/B(E) = (3/2)^m_E,
```
where m_E is the multiplicity of the longest chain length minus one. Indeed at L=E−1 all shorter factors still equal 2 and every length E contributes 3; at L=E all contribute 2. Strip (1+ceil(E/L))^m_E from every rank, and repeat. When the residual sequence is constant, all surviving chains have e_i=1; their number is its binary logarithm. This reconstructs the profile uniquely, including the empty residual sequence of rank 1. Only the finite prefix through the plateau is needed.

For the proper-board rank in the both-nonlinear range L≥2 the same induction determines all multiplicities of exponents ≥3, but cannot separate exponent 1 from 2: their factors are identically 2 there. One additional *full-board* value B(1) distinguishes the two, because after removing larger factors it equals 2^m_1 3^m_2. Consequently the prime-cube profile has B(1),B(2),B(3)=(4,3,2), whereas the quadratic–squarefree profile has (12,8,8). For an abstract board without the zero row/column at L=1, those first ranks are two less in the respective proper divisor convention. This refines the [divisor-balance quotient](./euler-floor-staircase-divisor-row-quotient.md) without mistaking weighted floor counts for unweighted ranks.
