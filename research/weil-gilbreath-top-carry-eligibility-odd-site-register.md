# Top-carry fold eligibility is exactly an odd-site parity register

At depth d=2^k−1 from the half-gap row, k≥2, the top carry layer contains 3^(k−2) folds. The **unsigned eligibility mask**, meaning the parity of the signed difference before each fold, has exactly
```
2^(k−1)−1 independent binary coordinates
```
on formal inputs. They are the adjacent differences of the mod-4 marks on the **odd-indexed primes only**. The other prime marks cannot affect this mask. The sign of an eligible fold remains separate data.

## Proof by two reflected edges

Write G_i=(p_(i+1)−p_i)/2 for the initial half-gaps. At fold (t,i), with t=0 for the first absolute-difference row, the parity of the input difference is the binary linear read encoded by z^i(1+z)^(t+1) on G. This is because absolute difference is addition modulo 2.

Use [the reflected top-layer coordinates](https://github.com/eliottcassidy2000/math/blob/dabc35bcf0d60bd61b898fc16f223ed8cda3894b/research/gauss-gilbreath-top-carry-reflected-rule90-copy.md): for M=2^(k−2)−1 the fold slots have i=2(M−u)+1, t=2(u+v), with u&v=0. Hence their read polynomials are
```
z(1+z) · y^(M−u)(1+y)^(u+v),    y=z².
```
The bracket has degree ≤2M. To see that the bracket spans the entire space of degree ≤2M, take first u=0 and v=0,…,M; these polynomials span the subspace divisible by y^M by their distinct degrees. Then take v=0 and u=1,…,M; their lowest degrees M−u are distinct and range from M−1 to 0. The union is a basis. Multiplication by z(1+z) is injective. Therefore the top eligibility reads are exactly equivalent to the coordinate vector
```
G_(2j+1)+G_(2j+2) mod 2
  = (p_(2j+3)−p_(2j+1))/2 mod 2,    j=0,…,2M .
```
The rank is 2M+1=2^(k−1)−1. All these vectors occur on formal odd inputs (the odd-indexed prime marks may be set recursively); this is not a claim of independent realization on consecutive primes. Preserving the odd-indexed marks up to a common shift modulo 4 therefore preserves every top eligibility bit.

For a signed fold difference D, the negative part has parity 1 precisely when the fold is eligible and D<0. So at modulus 2^(k+1), the top contribution is 2^k times the number modulo 2 of negative signs among the eligible folds. This separates checking whether a slot can contribute from checking whether it actually contributes. The rank statement concerns eligibility, not the nonlinear negative-part mask.

## Depth 15 and the actual-prime witness

At k=4 the nine positions in row-major order are (0,7),(2,5),(2,7),(4,3),(4,7),(6,1),(6,3),(6,5),(6,7). The formal rank is seven: with slots numbered from zero the eligibility XORs on {1,2,3,6} and on {1,2,4,7} vanish and generate every relation. The [consecutive-prime pair](https://github.com/eliottcassidy2000/math/blob/9c469857711c8abdf3075f83a551a394ad90e025/research/fermat-gilbreath-third-carry-all-mod4-one-slot.md) has common eligibility word 010000110. Its negative-part words 000000110 and 000000010 differ precisely at the eligible slot (6,3). Direct fold and GF(2) replay check these lists and the rank sequence 1,3,7,15,31,63,127 for k=2,…,8.

The [all-precision fold ledger](https://github.com/eliottcassidy2000/abstract-structures/blob/b638116764979e64add20f383ce564b33104e749/abstract-concepts/gilbreath-dyadic-all-precision-carry-ledger.md) counts slots rather than the rank of their parity supports. The [one-site chain rule](https://github.com/eliottcassidy2000/math/blob/67ff52470dd860d5fb887764d829d7685113dc98/research/weil-gilbreath-one-site-all-precision-gate-chains.md) keeps a moved source and studies amplitudes inside a chamber, not just binary eligibility. The [reflected edge-and-corner law](https://github.com/eliottcassidy2000/abstract-structures/blob/5fca3280dbf1d88b95dbc6a3e8872a99a48ae5a5/abstract-concepts/gilbreath-triangular-carry-fractal-edge-and-corner-laws.md) measures an edge in a tilted spatial limit; here two finite edges give an exact basis. No left-wall consequence follows.
