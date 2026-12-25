# Odd-power 9/8 rail: exponent affine classes, additive energy loss, and carry-tree bound (2026-12-25)

**Scope:** finite-depth survival on the Plasma two-block rail, not full Collatz descent. This extends Lagrange's signed-digit shift census and Hadamard/Littlewood's complete-period power deck. Source: [Plasma two-block words](https://github.com/plasma-ai/collatz/blob/356812b5f350b4c518d42897b2b8d17495ff7754/paper/parts/p05_non_reaching_orbits/two_block_words.tex#L183-L283), [complete-period proof](https://github.com/eliottcassidy2000/each-problem/commit/e30969fb2280f984ebea4bdab9cfd349aa08c2d6). Historical lenses: [LRC energy versus cover](../07-reflections/lrc-additive-energy-majorization-codex-s103.md), [signed successions](https://github.com/eliottcassidy2000/math/commit/e2b8f2fd09715bbb46f0fc8f9ac76a7cc23f109d), [attainable vectors vs hull](https://github.com/eliottcassidy2000/math/commit/223a79e08677127a0e9d774a9fa4b520699a5a88).

Let S_k be the h residues mod 8^k admitting k updates 8h'=9h+s, s=0 or 1, and E_k(a) the j residues for h=(a^(2j+1)+5)/2 in S_k. As previously proved, the only compatible bases are a=3 mod 8 or a=9 mod 16, with r=v2(a²−1)=3 or 4; set P=2^(3k−r+1). Each deck has 2^(k−1) indices. The following refinements use actual signs and not just the size of the deck.

## 1. Exactly two affine deck families

For a,b in the same good class, odd powers of a modulo 2^(3k+1) exhaust respectively the coset 3 mod 8 or 9 mod 16. This follows by LTE and equality of cardinalities. Thus b=a^u for an odd u modulo 2^(3k+1), and b^(2j+1)=a^(2(uj+(u−1)/2)+1). Index map j→uj+(u−1)/2 modulo P is affine invertible. Consequently every additive relation, difference histogram (up to multiplying addresses by u), and additive energy depends only on the good class, not on the base's height. This is stronger than the equal cardinality of all decks. The inverse limit gives the analogous affine equivalence over Z_2.

## 2. Sharp finite-energy loss at depth four and a general upper bound

The prefix at first depth is unique. Each lift to the next depth has two children in a modulus multiplied by 8; their two new base-8 digits have odd difference. Indeed if h1,h2 share a prefix of t blocks but next digit differs, v2(h1−h2)=3t (the common affine map multiplies the difference by 9^t/8^t). LTE translates this to v2(j1−j2)=3t−r+1, exactly the old exponent period's valuation.

Write A_k=E_k(a); energy E(A)=#(x,y,z,w) with x+y=z+w mod P. A compatible quadruple upstairs must have a compatible parent quadruple downstairs. Let its four child digit sets B_i be two-point subsets of Z/8 whose differences are odd. The equation on the children is b1+b2=b3+b4+c, with a fixed carry c. Each pair sum distribution has four unit contributions, either four distinct sums or one double and two singles: two doubles would imply a nonzero pair difference of order 2, impossible here. Its squared norm is therefore ≤6. Cauchy–Schwarz yields at most 6 compatible child quadruples, for *any* parent carry and digit positions. Hence
E(A_k) ≤ 6 E(A_(k−1)).
At depth 4 exact energy is 176, not 216=6³, for both affine deck classes, giving for every k≥4
E(A_k) ≤ 176·6^(k−4).
In contrast the additive h-coordinate on a fixed initial rail digit is the genuine signed-digit product with energy 6^(k−1). The logarithmic power-coordinate dictionary is therefore not Freiman order two, despite preserving the complete branching tree and all distances up to the LTE scale. At depth four there are 35 exponent differences rather than 27 rail differences. The number of distinct exponent differences is at least |A_k|^4/E(A_k), so for k≥4 it is at least (16/6)^(k−4)·4096/176 (the integer ceiling is understood). These are finite modular bounds and do not certify a particular integer exponent.

## 3. Exact replay
Columns: base, k, count, energy, signed-digit comparison, distinct differences.
```
3 1 1 1 1 1
3 2 2 6 6 3
3 3 4 36 36 9
3 4 8 176 216 35
3 5 16 880 1296 129
3 6 32 3872 7776 537
3 7 64 17552 46656 2107
3 8 128 75248 279936 8481
3 9 256 324392 1679616 33919
3 10 512 1360968 10077696 135819
9 1 1 1 1 1
9 2 2 6 6 3
9 3 4 36 36 9
9 4 8 176 216 35
9 5 16 856 1296 133
9 6 32 3848 7776 537
9 7 64 17616 46656 2085
9 8 128 75632 279936 8403
```
Independent integer replay (Python 3):
```python
from collections import Counter
def good(h,k):
    for _ in range(k):
        d=h%8
        if d not in (0,7):return False
        h=(9*h+(d==7))//8
    return True
for a in (3,9,11,19,25,27,41,57):
    r=3 if a%8==3 else 4
    prev=[0]; p=1
    for k in range(1,11):
        P=2**(3*k-r+1)
        prev=[j for x in prev for j in range(x,P,p)
              if good((pow(a,2*j+1,2*8**k)+5)//2,k)]
        p=P
        c=Counter((x-y)%P for x in prev for y in prev)
        E=sum(v*v for v in c.values())
        assert len(prev)==2**(k-1)
        assert E<=6**(k-1)
        if k==4:assert E==176 and len(c)==35
        if k>=4:assert E<=176*6**(k-4)
        print(a,k,len(prev),E,6**(k-1),len(c))
```

The observed energy is much lower than the proved upper for deep decks. For a=3, k=10: 512 survivors, E=1,360,968, 135,819 differences. An asymptotic O(4^k poly(k)) would substantially improve the shift-net lower bound. The valuation trie alone cannot imply it (the affine h deck retains 6^(k−1)). Next target is a carry-sensitive estimate using the varying 2-adic logarithmic derivative, not another census of bit positions.
