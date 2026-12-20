# Period-five carry parity ties are classified; period seven can hide a nonzero digit sum

Continue [Hadamard's odd-period tie criterion](https://github.com/eliottcassidy2000/math/blob/b5ac4efbc5177e007d0b09df407c1f3a9274038f/research/hadamard-pascal-carry-all-period-irrational-oscillation.md): a block of odd length has real roots of equal magnitude iff its signed carry transfer has trace zero. Let q be an odd prime, h=(q−1)/2, and write the centered digits as x_i=d_i−h. The number of ordered length-five blocks giving an exact tie is
```
35 h² + 5 h + 1.
```
Every such tie has zero total centered digit sum, as do the odd-period ties of length one and three. **This fails at length seven**: in every prime q≡1 mod 3, q≥7, there is a trace tie with nonzero total centered sum. In base 7 a witness in low-to-high digit order is (6,3,6,3,4,2,5).

## Exact length five

Use K(t)=[[t,q],[1,0]], t=2x. The trace modulo q is the product of the t's, so some digit has t=0. Cyclically place it inside three adjacent factors and use K(u)K(0)K(v)=q K(u+v). The reduced length-three block is bounded by |t|≤2(q−1). Each t is even and q is odd, so the only such even multiple of q is 0. The trace modulo q therefore forces a zero in the reduced triple too. Once that happens its trace is q times its centered t-sum. The sums before and after merging agree.

Consequently the following cases are exhaustive and sufficient throughout (zero means middle digit).
- One zero: its two cyclic neighbors are a complementary nonzero pair, as are the remaining two. Count 5(q−1)^2.
- Two zeros: the zeros must be nonadjacent, and the remaining three centered nonzero digits must sum to zero. Adjacent zeros would merge to a triple of three original nonzero digits. There are five placements of the separated pair and 3h(h−1) ordered nonzero triples (choose the exceptional sign and two positive magnitudes of sum at most h).
- Three zeros: choose their three positions, and the remaining pair must be nonzero and complementary. Count 10(q−1). Four zeros fail, and five give one block.

This adds to 35h²+5h+1. The first values at primes 3,5,7,11 are 41,151,331,901, checked by multiplying the two-by-two matrices.

## A new period-seven mechanism

Set t=(q−1,0,q−1,0,2,−2,2(q−1)/3). These are legal **even** t-values for the stated primes, giving the base-7 digits listed above. Two zero contractions reduce them to q² times the transfer of the triple (2q,−2,2(q−1)/3). Its trace vanishes by the cubic formula abc+q(a+b+c), even though no entry of the reduced triple is zero and the original centered sum is nonzero. The aggregate 2q is the first place the shorter-block obstruction fails: expanding the allowed interval of the intermediate t-values can create a nonzero multiple of q. Lengths one, three, and five cannot have this mechanism by the preceding classification.

Compare the [two-digit Jordan classification](https://github.com/eliottcassidy2000/math/blob/e1bfc174b43f2860f528d6597c47c7acee736083/research/erdos-gilbreath-two-digit-parity-jordan-classification.md), the [even-period prime-base negative resonance](https://github.com/eliottcassidy2000/math/blob/5effb85bbbdc0f608e9271a470f69f13925b1d4e/research/weil-gilbreath-prime-base-first-negative-carry-resonance.md), and the [odd-base carry variance extremizers](https://github.com/eliottcassidy2000/math/blob/851fda965644644063d2a29f4f807636bb1df25d/research/gauss-gilbreath-odd-base-extremal-row-carry-variance.md). An odd-period equal-magnitude tie is not a Jordan block and says nothing about prime-gap values.
