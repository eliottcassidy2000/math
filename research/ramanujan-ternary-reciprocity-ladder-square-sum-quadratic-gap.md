# Square-sum edges on the 7, 21, 63 reciprocity ladder have a quadratic gap

Let L_i=(7·3^i−1)/2 and U_i=(7·3^i+1)/2 for i≥0. Thus the first rungs are {3,4}, {10,11}, {31,32}. The sum and the normalizations matter: this is the [marked reciprocity ray](https://github.com/eliottcassidy2000/math/blob/cc2c7cf6feffdaf1fc58e78018ab6b5cc16c179c/research/collatz-reciprocity-ray-exact-dyadic-clock.md), not the separate length-31/32 reverse-tape boundary.

**Result.** Every square-sum edge between distinct vertices of the entire ray is U_(2k)–U_(2ℓ) with k<ℓ. If k≥8 then **ℓ≥k²**. The edge 4–32, with sum 36, is the unique edge at two-rung separation, and the only edge found among the first 401 eligible upper vertices. This is an unconditional restriction, not an exclusion of arbitrarily wide edges.

## 1. Which side can see a square?

For i≤j put d=j−i and A=7·3^i(1+3^d)/2. The lower–lower, mixed, and upper–upper sums are A−1,A,A+1. Lower–lower is −1 mod 7, impossible. For a mixed sum with d odd, v₂(A)=1 because 3^d≡3 mod 8. With d even, v₇(A)=1: ord₇(3)=6 and 3^d≠−1 mod 7. Thus no mixed edge even at the same rung.

For upper–upper with d odd, (1+3^d)/2≡2 or 6 mod 8; then A+1≡3 or 7 mod 8. For d even and i odd, (1+3^d)/2≡1 or 5 mod 8, 7·3^i≡5 mod 8, and A+1≡6 or 2 mod 8. Only even i,j are left.

Write i=2k,j=2ℓ,h=ℓ−k and C=7(1+9^h)/2. Then the square condition reads z²−1=C·9^k. The two factors z−1,z+1 are positive odd, coprime, and differ by two; moreover 3∤C. For h=1, C=35. When k=0 the only divisor partners at distance two are 5,7, giving z=6. For k≥1, the factor not containing 3 is 1,5,7 or 35 and the other is the complementary divisor times 9^k. The only potentially comparable pair is 35 and 9^k, never at distance two; the other three choices already miss by more than two at k=1. This proves the exact claim at two-rung separation.

## 2. Wide edges have to be quadratically far apart

Assume k≥8, and put N=9^k. Let vN be the factor containing all the 3-adic powers; then C=Nv²±2v. The factor not containing 3 is ≤C, so N≤C+2<9^(h+1) and k≤h. If h=k, then C=7(N+1)/2 is strictly between N+2 and 4N−4; no v≥1 works. Thus t=h−k≥1. For v≥2·3^t we would have Nv²−2v≥4N9^t−4·3^t>7(1+N9^t)/2, impossible. Consequently for the odd integer δ=2v²−7·9^t,
```
Nδ=7∓4v,   |δ|≤11·3^t/N,   (Nδ−7)²=56·9^t+8δ.
```
In particular δ≠0, so 3^t≥N/11 and t≥k.

Now suppose t≥kj for an integer j≥1. In Z₃ the small-root congruence in δ is uniquely determined mod N^j: the difference of the expressions 8z−(Nz−7)² at two z is their difference times a 3-adic unit. Its solution is the j-term truncation of
```
P(N) = (49/8) Σ_{a≥0} Cat_(a+1) (−7N/8)^a,
Cat_m = binom(2m,m)/(m+1).
```
Indeed 8P=(NP−7)² is the formal identity from the Catalan series C(s)=1+sC(s)². Therefore N^j divides 8^j(δ−P_j(N)). The integer on the right is nonzero: v₂(Cat_m)=s₂(m+1)−1, with s₂ binary digit sum, by the factorial valuation formula. Hence the successive summands of P_j(N) have strictly decreasing 2-adic valuation, since N is odd and the denominator accrues three bits at each step; P_j(N) is never an integer. This is the key mismatch: a forced 3-adic approximation is to a provably nonintegral dyadic rational.

Using Cat_m≤4^m gives |P_j(N)|≤32(4N)^(j−1). For j≤floor(k/2) and k≥8 one has N≥16·32^j. Thus
```
|δ| ≥ N^j/8^j − |P_j(N)| ≥ N^j/(2·8^j),
3^t ≥ N^(j+1)/(22·8^j),
t > 2k(j+1)−2j−3.
```
The final estimate implies t≥k(j+1) in the stated range, so induction starts from t≥k and reaches j=floor(k/2). Substituting into ℓ=2k+t gives ℓ≥k². The gap is not a statistical consequence of a wheel: it uses the exact coprime factors and the nonintegral truncated root. The nearby [Beal ledger](https://github.com/eliottcassidy2000/math/blob/02ad350f2a10ceea6d5481dcc6dbc3d9fe31d29c/research/ramanujan-beal-equation-ledger-level-two-and-noncm-marked-fibre.md) has a complementary use of a denominator-controlled truncation, in the length-13 repunit argument. Here the truncation is Catalan rather than a real cubic-root estimate.

## 3. What Zsigmondy, Chan–Pak, and Collatz each read

* The sums S_i=7·3^i meet 2^m−1 **only at (i,m)=(0,3),(2,6)**. For i≥1, 3|2^m−1 gives even m and 7|2^m−1 gives 3|m. Then (2^(m/2)−1)(2^(m/2)+1) has coprime factors >1, and 7 lies in the first. Its valuation in S_i is one and the second must use 3, so the first equals 7, forcing m=6. For i=0 recover m=3. The first supplies the primitive prime 7; the sixth layer in 2^6−1 supplies no order-six prime, the classic [Zsigmondy exception](https://zenodo.org/records/2131326). In the *base-three* clock 7 instead has exact order six: 3^6−1=8·7·13, with 13 of order three. More generally S_j−S_i=7·3^i(3^d−1) has a primitive prime of the base-three factor outside {2,3,7} for every d≥3 except 6. In the plus factor 3^d+1 this holds for d≥2 except 3, by applying Zsigmondy at exponent 2d. These are order statements, not tests that the new valuation is odd.
* For Hamiltonian path counts, the [all-order exclusion](https://github.com/eliottcassidy2000/math/blob/1af639e29989b45d16b44ca2bdeca23df9111ce1/01-canon/theorems/THM-1370-h-spectrum-omits-7-21-all-n.md) and [63 witness and persistence](https://github.com/eliottcassidy2000/math/blob/1af639e29989b45d16b44ca2bdeca23df9111ce1/05-knowledge/results/chanpak_63_group_actions_20261129/README.md) settle this one ray: 7 and 21 are absent, 63 and every later term are attained. In an ordered join with one directed 3-cycle every Hamilton path concatenates a path in each piece, so the count triples. That operation is neither a one-arc flip nor a claim of sevenfold symmetry at 63. [Chan–Pak, Conjecture 6.2](https://www.math.ucla.edu/~pak/papers/DominoPermanent16.pdf#page=17) is broader and remains distinct.
* At the two Mersenne rungs, U_i is a power of two and L_i=U_i−1. They have complementary initial Collatz shortcut tapes of lengths 2 and 5, respectively. At the middle rung (10,11), the larger seed reaches the smaller in five shortcuts. In the original plus dynamics, the first common vertices for the three pairs are 4,10,8 with approach lengths (3,0),(0,5),(64,2). The square edge joins the **upper entries of the two Mersenne rungs**, not the two vertices of any one pair. Its sum 4+32=36 does not mean either endpoint's orbit reaches the other.

## Finite replay

For k=0,...,400 use U_(2k)=(7·9^k+1)/2, then for all 80,200 unordered distinct pairs, reject square nonresidues modulo 16,3,5,7,13,17,19,31,37,73,97,109 and take exact integer square roots of the 282 survivors. The sole successful pair is (k,ℓ)=(0,1), root 6. The theorem above is independent of this scan; neither establishes that the square-edge graph has only one edge.

## 4. The whole infinite ladder has only finitely many square-sum edges

This follows from the gap and [Ridout's restricted-denominator theorem](https://www.cambridge.org/core/journals/mathematika/article/abs/rational-approximations-to-algebraic-numbers/9B22B10EFDE4FFC405FCAAFB12C67D3C). If infinitely many edges existed, the larger index ℓ would be unbounded. Apart from finitely many index pairs, ℓ≥4k: this follows for k≥8 from the quadratic bound and is automatic as ℓ grows for any of the eight remaining k. Set q=3^ℓ and α=√(7/2). The square identity gives

```
0 < z/q − α = [(7/2)·3^(2k)+1] / [q²(z/q+α)] = O(q^(−3/2)).
```

After reducing z/q, the denominator is still a power of 3 and is at most q, so the approximation is eventually better than the reduced denominator to the power −5/4. The fractions approach the irrational α, so their reduced denominators are unbounded along any putative infinite set. Ridout's theorem allows only finitely many such rational approximations to an algebraic irrational with denominators supported on {3}, a contradiction. Thus there are only finitely many square-sum edges altogether. This use of Ridout does not give a usable last index; the sole scanned edge 4–32 is not asserted globally unique.
