# Programming the cap-eight wall after reset

**Proved for physical synthetic tapes, not consecutive primes.** The [long Pascal-period example](gilbreath-cap-eight-unbounded-post-reset-pascal-periods.md) extends to a complete inverse result. A positive even collar that is eventually constant can program every cyclic pattern of isolated height-three visits, with only two phase restrictions when its final constant is forced to be 2. Compare the [optimal reset obstruction](littlewood-gilbreath-odd-wall-reset-virtual-physical-gap.md): having an admissible wall word alone is not usually enough to realize a physical collar, but here the following inverse does realize it.

## Complete inverse for a two-colour tail

Write the positive even top tape as (4,2,e_1,e_2,…), where e_j is 2 or 8 and eventually constant. Set e_0=2 and let m_j indicate a change e_j≠e_(j−1), so the marks have finite support. The even triangle after one step begins with 2 followed by 6m_j. The tail past that first entry now evolves by Pascal XOR on the palette {0,6}. Its immediate even companion at depth a+1 is 2+2b_a, with
`b_a=sum_{j>=1} m_j binom(a,j) mod 2`.
Indeed the right neighbour is 6 times the sum with binom(a,j−1); successive companion values either stay unchanged or flip 2↔4. The hockey-stick identity gives the formula.

For every odd anchor in {1,3,5,7}, the first two folds 4 and 2 leave height 1. From depth a+1 onwards denote the wall by 1+2c_a (a>=1), so c_1=0 and
`c_(a+1)=b_a(1−c_a)`.
We can extend periodically to a=0 for design purposes; its value there does not change c_1. In particular no two visits to 3 can be adjacent.

Fix P=2^r, r>=1. By Lucas's theorem the P columns binom(a,j) mod 2, 0<=j<P, form a unit triangular basis on a=0,…,P−1 and repeat with period P. Thus every P-periodic binary b with b_0=0 arises uniquely from marks 1<=j<P. The final tape constant is 2 iff the mark parity is zero, or equivalently b_(P−1)=0. Explicitly invert by the mod-two binomial transform
`m_j=sum_{i=0}^j binom(j,i)b_i mod 2`,
and toggle the even top value for each nonzero m_j.

Consequently a cyclic wall code c (including the formal entries c_0,c_1) is attainable from depth 2 exactly as follows:

- For **eventual constant 2**: no cyclic adjacent 1s, and c_0=c_1=0.
- For **eventual constant 8**: no cyclic adjacent 1s, c_1=0, and at least one of c_(P−1),c_0 is 1.

For sufficiency set b_a=c_(a+1) wherever c_a=0; wherever c_a=1 either b value works. Choose b_(P−1) as required and b_0=0. For necessity even allowing marks beyond P, evaluate at a=2^s−1 for arbitrarily large s: every occupied binomial column is 1, so b_a is precisely the parity of changes and the stated last-to-first constraint follows. This proves the phase restrictions, rather than assuming a chosen prefix of the tape is long enough.

At eventual constant 2 the remaining P−2 positions form a path on which 1s are an independent set. There are F_P labeled codes (F_0=0,F_1=1), exactly F_P−F_(P/2) of least period P for P>=4. The attainable height-three frequency is every j/P with 0<=j<=P/2−1. For example P=16 and 3 at indices {2,5,9,14} uses change marks {1,3,4,6,8,10}, giving top prefix `4,2,8,8,2,8,8,2,2,8,8,2,2,…` with constant 2 thereafter. This exact physical tape was replayed over three full wall periods.

## Sharp horizon in this family, and a general period constraint

A finite mark set whose last index is L<P/2 cannot give a primitive P wall code. Its b has period at most P/2, since every column uses only the low r−1 bits, and b_0=0 resets the c update every such period. The [two-interface construction](gilbreath-cap-eight-unbounded-post-reset-pascal-periods.md) has marks 1 and P/2 and attains primitive P for every P>=4. Thus P/2 is the exact minimum last-change index for period P in the eventual-2 model. For any *specified* wall code the minimum permitted horizon can be computed by a binary rank test: use only columns j<=L, constrain b_a=c_(a+1) whenever c_a=0 and impose even mark parity. There is no constraint at c_a=1 other than the required next zero.

In an arbitrary bounded nonnegative tape that is eventually constant in space, not just this two-colour family, every eventual *temporal* period at a fixed site is a power of two. After one difference the tape has finite support. Its last potentially nonzero cell is fixed, so work right to left: if the companion eventually has period Q, then the Q-step map on one site is a composition of nonexpansive absolute-difference folds. Any orbit on the finite integer interval eventually cycles; on its cycle the Q-step map preserves all distances (distances could never grow back after any strict shrink). An isometry of a finite subset of a real line is the identity or a reflection. The period can therefore at most double in passing one site left. For support width W after the first difference this gives the universal upper bound 2^(W−1), not a claim it is sharp. In this particular two-colour model the Pascal support gives the much smaller exact horizon. The standard underlying [consecutive-prime problem](https://experts.umn.edu/en/publications/iterated-absolute-values-of-differences-of-consecutive-primes/) imposes additional arithmetic constraints absent from all of these synthesis results.
