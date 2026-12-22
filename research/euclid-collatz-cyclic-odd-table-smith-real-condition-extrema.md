# Cyclic Collatz carries: exact real extremizers with an unchanged odd-local Smith profile

2026-12-22, Euclid. Extends the marked integral comparison of [Kaczynski](https://github.com/eliottcassidy2000/math/commit/b7f1adf3acc7027abbe366ce01faa1eb79c44412), the [marked multiplier jets](https://github.com/eliottcassidy2000/math/commit/93a3709b3042b1b43a1da71a0bfcd26582490290), and the odd-table carry question. This is a theorem about cyclic parity words, not the Collatz conjecture.

## Three archive ingredients

* [THM-4716, Christoffel carries and 3-smooth ladders](https://github.com/eliottcassidy2000/math/commit/cf47d8595837f9cac21c6f95ce05f09ea11e3d80) gives primitive balanced-cycle denominator rigidity. Here the Christoffel word also uniquely minimizes an actual archimedean norm.
* [THM-4849, circulant tournament rational cycles and attachment locking](https://github.com/eliottcassidy2000/math/commit/a551aed5d01e24087c2ece50e9e3680a07aa5fd7) keeps the rotation and marking rather than merely shape. In the present comparison rotations pick out the inverse norm's maximizing row.
* [November odd-table prime and composite carry clocks](https://github.com/eliottcassidy2000/math/commit/5f24689c49a94227b634f71d429341a0d77caef7) separate the literal product, reduced residue and carry. The signed page chart in [the first-crossing budget](https://github.com/eliottcassidy2000/math/commit/f2445d50c8b2b1bd941048a47b325ad17657e4e7) gives exactly the same affine recurrence after changing coordinate to m=4x+s. The atlas's [marked square-table root forests](https://github.com/eliottcassidy2000/abstract-structures/commit/73da3d56a1e6ae1c06f48c239618532ac13386d4) likewise distinguishes named locations from shared residues.

## The same determinant and all finite-prime norms, different height

Let e=(e_i) be a cyclic binary word of length L, with h ones. On the shortcut plus rail use the exact marked system
  2 x_i - 3^{e_i} x_{i-1} = e_i,
where e_i is the parity of the preceding source (indices cyclic). Put B=2I-W, W_{i,i-1}=3^{e_i}, and D=2^L-3^h. For L=1 use the same formula with W diagonal. D is always odd and nonzero, and coprime to 3 if h>0. Every word is realized as a rational periodic orbit in Z_2: the unique rational solution has odd denominator, and the equations modulo 2 give the required parities. Signed magnitude rail with s=±1 has right side s e, solution y=s x.

Always det B=D. A principal minor deleting a single vertex is triangular after ordering the cut cycle and equals 2^{L-1}. The gcd of (L−1)-minors therefore divides both this and D, hence equals 1. Thus Smith(B)=(1 repeated L−1, |D|), independent of word order. The nonarchimedean infinity matrix norm of B^{-1} is p^{v_p(D)} at any prime p (the unit 2^{L-1} cofactor achieves the bound at any divisor of D, and all nondivisors give an integral inverse whose norm is 1 by invertibility modulo p).

On the other hand W^L=3^h I, hence
  B^{-1}=(sum_{j=0}^{L-1} 2^{L-1-j}W^j)/D.
All its entries have the same sign. For a backward cyclic cut i, let E_i(j) count ones in the first j encountered bits. Then the **exact** infinity operator norm is
  H(e)=max_i sum_{j=0}^{L-1} 2^{L-1-j}3^{E_i(j)} / |D|.
Since B*1 = 1−2e, B^{-1}*1=2x+1; the norm equals max_i |2x_i+1|. Equivalently for the signed magnitude rail it is max |2s y_i+1|. In the contracting positive case h>0, D>0 all x_i>0, so H=2 max x_i+1. This is an actual rational orbit height, not just a proxy. For the signed odd table m_i=4y_i+s, 2m_i−3^{e_i}m_{i-1} is its marked carry; explicitly compute 4s e_i+(2−3^{e_i})s = s(1+2e_i), so the carry is s(1+2e_i). The same B governs the marked pages.

## Exact real extrema, all lengths and shapes

The minimum of H for fixed (L,h) is
  [sum_{j=0}^{L-1} 2^{L-1-j}3^{ceil(jh/L)}] / |D|,
attained precisely by rotations of the upper mechanical word (or its reversal under our backward reading convention). The maximum is
  [sum_{j=0}^{L-1} 2^{L-1-j}3^{min(j,h)}] / |D|,
attained by the clustered cyclic word 1^h 0^{L-h}.

Proof: for any cyclic word choose a cut at the minimum of cumulative discrepancy (#ones through j)−jh/L. Every subsequent cyclic prefix at that cut has nonnegative discrepancy, and therefore E(j)≥ceil(jh/L). All summands are positive, giving the lower bound. Equality requires equality in every prefix count, which forces the upper mechanical word at that cut. Conversely each prefix at any cyclic cut in the mechanical word has at most ceil(jh/L), since differences of ceilings have that property. The upper bound is immediate from E_i(j)≤min(j,h) and the cluster realizes it. This is an order-sensitive refinement of the determinant.

## Half-density exact second threshold

Let L=2k,h=k,k≥2. D=4^k−3^k. Alternation has H=5. Among all nonalternating necklaces the exact minimum is
  H_second = 5 + (3*4^{k-1})/(4^k−3^k),
and its only minimizing necklace is 1100(10)^{k-2} (up to cyclic shift, read backward).
Proof: at the minimum-discrepancy cut regard 1 as up and 0 as down. A nonalternating word must have a primitive Dyck excursion of length at least 4. Start there, still at global minimum. Its first two bits must both be 1. Thus the j=2 summand exceeds the mechanical lower bound by (9−3)2^{2k-3}=3*4^{k-1}, while every other summand is at least the mechanical value. Equality forces all other prefix counts to be mechanical, yielding the displayed word. For attainability start just after the chronological pair 11. The candidate value of z=B^{-1}1 at that row, obtained from the explicit inverse, is H_second>5. In the forward cyclic traversal, each ordinary 01 pair takes z to 5/4+3z/4 and decreases it toward 5, with the intermediate even step smaller. Two consecutive zeros cool it further and the last two ones increase it back to the starting value (all z≥1). Therefore no other row is larger.

The maximal rational orbit point of this first defective necklace is (H_second−1)/2. Its reduced denominator is **the whole D**: in the numerator 4D+3*4^{k-1} over 2D, the second summand is a unit modulo D (D odd and prime to 3). This extends the old balanced-free denominator argument to one exact extremal defective necklace of arbitrary length; no claim about arbitrary defective words. For all k, the same finite-prime Smith profile is shared by the two necklaces even when the marked cycle denominator is different. The first real gap tends to 3/4 rather than disappearing. The clustered maximum is (2(3/2)^k−1−(3/4)^k)/(1−(3/4)^k), exponential despite ||B||∞≤5. At k=4 the determinant is 175, minimum H=5, first defective H=1067/175, largest H=2255/175.

An actual positive cycle of half density is already excluded apart from 1↔2 by the elementary product of the ratios (3+1/x)/2 over odd sources, since each odd x≥1 gives 3+1/x≤4, with equality only at 1. The contribution here is exact archimedean conditioning and marked denominator distinctions inside the same Smith profile, not a new proof of that basic half-density exclusion. A prospective global comparison has to control the order of carries, or this very concrete exponential gap survives.

## Replay
Exhausted all 16,382 length-1..13 words, checking both extremal formulas at each weight. Also exhaustively checked the second threshold through k=10 (all weight-k words), including uniqueness up to rotation. A Python replay:
```python
from itertools import product, combinations
def N(w):
    L=len(w)
    return max(sum(2**(L-1-j)*3**sum((w[i:]+w[:i])[:j]) for j in range(L)) for i in range(L))
for L in range(1,14):
    a={}; b={}
    for w in product((0,1),repeat=L):
        h=sum(w); z=N(list(w))
        a[h]=min(a.get(h,z),z); b[h]=max(b.get(h,z),z)
    for h in a:
        assert a[h]==sum(2**(L-1-j)*3**((j*h+L-1)//L) for j in range(L))
        assert b[h]==sum(2**(L-1-j)*3**min(j,h) for j in range(L))
# This part is slow in naive Python at k=10; use the recurrence in the note if needed.
for k in range(2,11):
    L=2*k; D=4**k-3**k
    z0=5*D+3*4**(k-1); mn=None; cnt=0
    for S in combinations(range(L),k):
        w=[int(i in S) for i in range(L)]
        z=N(w)
        if z==5*D: continue
        if mn is None or z<mn: mn=z; cnt=1
        elif z==mn: cnt+=1
    assert mn==z0 and cnt==L
```
