# The 7, 21, 63 ladder has sparse square-sum edges

Put a_r=(7·3^r−1)/2, b_r=(7·3^r+1)/2 for r≥0. The first three pairs are (3,4), (10,11), (31,32). They satisfy
```
a_(r+1)=3a_r+1,       b_(r+1)=3b_r−1,       a_r+b_r=7·3^r.
```
This keeps the two signed **odd numerators**. It is not a simultaneous pair of legal odd Collatz moves: exactly one of the two entries is odd, and the shortcut also divides by two. The archived [marked reciprocity ray](https://github.com/eliottcassidy2000/math/blob/cc2c7cf6feffdaf1fc58e78018ab6b5cc16c179c/research/collatz-reciprocity-ray-exact-dyadic-clock.md) tracks the legal parity windows and their exponent addresses.

## Three different clocks

- In the [Chan–Pak question](https://www.math.ucla.edu/~pak/papers/DominoPermanent16.pdf#page=17), 7 and 21 are the proposed omitted directed Hamiltonian-path counts; they are not counts of square-sum edges. The [archived finite tournament ladder](https://github.com/eliottcassidy2000/math/blob/1af639e29989b45d16b44ca2bdeca23df9111ce1/01-canon/theorems/THM-5271-the-count-is-a-potential-on-the-flip-metagraph-the-seam-ladder-implies-chan-pak-the-microcosm-3-1-6-1-21-the-square-sum-cycle-at-32-and-the-order-10-near-join-reach.md) has a tournament with 63 Hamiltonian paths. Once there is such a tournament, an ordinal sum with a directed 3-cycle multiplies its count by three: a path must finish the first block before moving to the next, so the choices multiply. This explains the certified ladder from 63 upward, not the status of 7 or 21 for all tournament sizes.
- For the [Zsigmondy clock](https://github.com/eliottcassidy2000/math/blob/1af639e29989b45d16b44ca2bdeca23df9111ce1/05-knowledge/results/zsigmondy_two_way_clock_marked_63_paths_20261208.md), 7=2³−1 supplies order 3. Although 2⁶−1=63 has no new prime, 21=3·7 already has full doubling order lcm(2,3)=6. The lift 21→63 changes available addresses but not that order: 2 has order 6 modulo 9. More generally for r≥1, ord_(7·3^r)(2)=2·3^max(1,r−1). Indeed v₃(4^m−1)=1+v₃(m) by lifting the exponent, so the order modulo 3^r is 2·3^(r−1); take the lcm with 3. Thus the three step types are new prime, composite assembly of old periods, and prime-power lift. None predicts a tournament path count.
- In the square-sum graph on this marked ladder, the first six entries induce exactly one edge, **4+32=6²**. Both endpoints legally halve twice on the plus rail: (4,32)→(2,16)→(1,8), and the square reappears as 1+8=3². The intermediate sum is 18, not square. This follows from synchronous even steps preserving the square class of a sum after every *two* steps, not from the sizes of the full square-sum graphs. The archived first Hamiltonian cycle on [1,32] is different from this six-vertex restriction.

## Square-sum sparsity beyond the initial rung

Let 1≤r<s. A square-sum edge between r and s must join **b_r to b_s, with both r and s even**.

For two lower entries the sum is −1 modulo 3. For a mixed pair the sum is 7·3^r(1+3^(s−r))/2. If s−r is even, its 7-adic valuation is one: 3 has order six modulo 7 and reaches −1 only at exponents 3 mod 6. If s−r is odd and the sum were a square, its factor 3^r requires r even and then 3^(s−r)+1=14y² for an integer y. Modulo 8 the left side is 4 and the right side is 0 or 6. For the two upper entries, their mod-8 residues at index r=0,1,2,3 mod 4 are respectively 4,3,0,7, so any pair involving an odd index fails mod 8. Modulo 5 also excludes the case when both indices are 0 mod 4.

In fact the later index must grow **quadratically** in the earlier one. For even r≥10 define
```
J = floor(log_28(3^r/2)).
```
If an edge exists then
```
s ≥ 2Jr − 2J log_3(8/7) − log_3 8 .
```
In particular, no fixed ratio s/r can support such edges as r tends to infinity. This bounds separation, not the total number of distant edges.

### Initial jump to s≥4r

Let u=3^r and z²=b_r+b_s=1+(7/2)(3^r+3^s). Since 3^r divides z²−1, write z=A u+ε with A≥1 and ε=±1. Then z≥u−1, which gives
```
u ≤ 2+(7/2)(1+3^(s−r)).
```
For even r,s with r≥10 this implies s≥2r: if s−r≤r−2 the right side is strictly smaller than u. Write s=2r+2L, L≥0. The equation becomes
```
(2A²−7·3^(2L))u = 7−4εA.
```
The right side is a nonzero multiple of u. Also z/u<2·3^L for u≥9, so A≤2·3^L and u≤7+8·3^L. Consequently L≥r−1. If L=r−1, then z/u² tends to √(7/18), and directly for u≥81 the equation gives .62<A/u<.63: square z/u² to get 7/18+7/(2u³)+1/u⁴, and use |z/u²−A/u|=1/u². It follows that 2<|4εA−7|/u<3 in either sign, impossible for a nonzero multiple of u. Thus L≥r, giving s≥4r.

### The 3-adic lift bootstraps the gap

Let S_j(u) be the Taylor polynomial of order j for √(1+7u/2) at zero. Its coefficient c_i for i≥1 is
```
c_i = (−1)^(i−1) 2·Catalan_(i−1)·7^i / 8^i.
```
Thus M=2^(3j−1) clears its denominators. The coefficient ratios in absolute value are at least 7/8, so for u≥9 the leading term dominates the total of the earlier terms geometrically. In particular
```
(7/8)^j u^j ≤ |S_j(u)| ≤ 2(7/2)^j u^j .
```
If s≥(j+1)r, the square equation modulo u^(j+1) gives z≡±S_j(u) there: their squares agree, both roots are units, and one of their sum and difference is a unit at 3. Now for j≤J,
```
0 < |M S_j(u)| ≤ 28^j u^j ≤ u^(j+1)/2 .
```
Therefore the congruence on the ordinary integer Mz forces z≥|S_j(u)|. But z≤√8·3^(s/2), giving the claimed lower bound with this j. Start at j=3 using s≥4r. For r≥10, the resulting bound is already ≥(j+2)r for every j≥3. This lets us increase j until J. The leading quadratic coefficient in the resulting lower bound for s is 2 log_28 3.

The lift is analogous in method, not in subject, to the archive's [marked square-sum port edits](https://github.com/eliottcassidy2000/math/blob/1af639e29989b45d16b44ca2bdeca23df9111ce1/research/square-sum-marked-21-7-and-24-8-port-edits.md): retaining the same marked vertices makes support constraints stronger than a global graph count. The proof is an arithmetic restriction on this ladder, not a proof of Collatz or of the missing Chan–Pak values.
