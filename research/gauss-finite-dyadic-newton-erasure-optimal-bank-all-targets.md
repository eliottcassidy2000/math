# Optimal finite dyadic Newton erasure banks for every target and erasure budget

22 December 2026. Extends [Heraclitus's finite pool online extension theorem](https://github.com/eliottcassidy2000/math/blob/590b7895e689b289aef3d8da13e565c387795665/research/heraclitus-rule210-finite-address-erasure-online-balanced-newton-compiler.md) and [unlimited dyadically balanced address selection](https://github.com/eliottcassidy2000/math/blob/46d9a7a99bb588581b7324eb581135095d25370c/research/gauss-rule210-balanced-pascal-unlimited-erasure-prior-stopping.md). A finite bank of physical integer sites must allow m successful reads with every success prefix Pascal-unit modulo 2, even when up to E queried sites erase. No site can be read twice. The question here is its minimum cardinality over arbitrary finite banks, not just consecutive banks.

**Theorem.** For m>=1 write
```
L = 2^floor(log2 m),    ell=2L-m,    H=2^ceil(log2 ell).
```
Then the exact minimum N(m,E) is
```
E=0:          m;
E odd:        L(E+1);
E even >=2:   L(E+1)+L-H.
```
The initial consecutive interval of that size attains it for every m,E. In particular, at power-of-two m this recovers m(E+1); for m=13, L=8, ell=3, H=4 the cost is 8(E+1) for odd E and 8(E+1)+4 for positive even E. For m=3,E=2 the minimum is 7, not only the previously demonstrated consecutive-bank upper bound.

The extra price on the even-erasure clock is exactly a packing of weak residue classes separated up to a depth chosen by the number of low-occupancy classes. It is not the next-power-of-two rounding of m.

## 1. Final-set geometry

By Heraclitus's hereditary extension theorem it suffices to require that after any deletion of <=E physical sites a balanced m-set exists. Put k=log2 L. For all m in [L,2L), every residue class mod L must supply at least one site. Exactly m-L classes must supply two, and ell=2L-m classes supply just one. Call these latter classes low.

A chosen mod-L class can supply two sites iff both its mod-2L children contain a site. Call a class disabled if this is no longer true. Since every class must survive, the only additional condition is that there be a balanced ell-subset of the L named residues containing all disabled classes. Indeed the low subset and its complement are both balanced iff all final m occupancies at coarser levels are balanced (the common base of one per residue cancels). At level k+1 and deeper, choosing the two sites in different children gives at most one site per class, so balance is automatic. This describes the exact final-set obstruction.

For two distinct mod-L residues x,y, a balanced ell-subset can contain them iff they are distinct modulo H. Necessity: at level H a balanced ell-set has at most one per residue. For sufficiency let 2^r be the largest power of two dividing x-y. Distinctness mod H implies 2^r<ell. A balanced set of size 2^r+1 containing x,y is constructed by taking one element in every class modulo 2^r, and the second in the class where x,y lie, using x,y as those two elements; these are distinct modulo 2^(r+1). All coarser occupancies are balanced automatically and every finer class has at most one point. Enlarge to ell using the hereditary extension property in the full L-residue universe. For ell=1 no pair qualifies, as the criterion states.

## 2. Lower bound on every possible finite bank

Let q=E+1. Every mod-L class needs at least q sites, since otherwise E erasures can empty it. Thus N>=Lq. This is the sharp lower bound when E is odd.

For positive even E=2h, q=2h+1. Call a class weak when it has exactly q sites. Such a class can be disabled by deleting all sites in its smaller mod-2L child, at cost <=h (possibly zero). If more than H classes are weak, two share a residue modulo H. The adversary can disable both using <=2h=E erasures, because their physical site sets are disjoint. No balanced ell low-set can then contain both. Consequently at most H classes may have only q sites, and every other class needs at least q+1 sites. This forces N>=Lq+L-H. This includes m=L, where H=L and the argument reduces to the ordinary survival count.

## 3. Sharp consecutive-bank constructions

For odd E=2h-1, take N=2hL. Every mod-L class then has h occurrences in each of its two mod-2L children. No class can be emptied, and disabling two would cost 2h>E. At most one class needs to be low. A balanced ell-set containing any one class exists by translation of a consecutive ell-set, so the final-set condition always holds.

For positive even E=2h take N=(2h+1)L+(L-H). Each of the first L-H classes has 2h+2 occurrences, split h+1,h+1 between its children; each of the last H classes has 2h+1, split h,h+1. These last H classes are consecutive mod L and pairwise distinct mod H. No class can be emptied. Three disabled classes cost at least 3h>E; two disabled classes must both be weak because (h+1)+h>E. Their residues are distinct mod H, hence by section 1 they extend to a balanced ell low-set. A single disabled class, or none, is easier. Thus every E-deletion pattern leaves a balanced m-set. By the online extension theorem the same finite bank supports every successive optimal-rank prefix without knowing the eventual deletion set.

When E=0 a consecutive m-set is balanced and trivially minimal.

## 4. Exact reproduction and scope

A recursive exact integer computation using the minimum-cut recursion from the finite-bank theorem verified the formula for m<=64, E<=63 across all 4,096 pairs (consecutive witnesses). A separate recursive optimization across all possible distributions of at most 75 addresses over binary, ternary and quinary residue-tree branches detected no case where a nonuniform split improved on the balanced bank; only the binary all-target theorem above is proved here. For binary the explicit lower bound is independent of that computation.

Replay of the 4,096 cases:
```python
from functools import lru_cache
@lru_cache(None)
def R(n,m):
    if m==0: return 10**20
    if m==1: return n
    if m>n: return 0
    a,b=n//2,(n+1)//2
    q,r=divmod(m,2)
    v=min(R(a,q),R(b,q))
    return min(v,R(a,q+1)+R(b,q+1)) if r else v
for m in range(1,65):
    L=1<<(m.bit_length()-1)
    H=1<<((2*L-m-1).bit_length())
    for E in range(64):
        n=m if E==0 else L*(E+1)+(0 if E%2 else L-H)
        assert R(n,m)>E and R(n-1,m)<=E
```

This theorem is a physical rank guarantee. If an adversary chooses erasures using the hidden variable, conditional probabilities need not retain the stationary Rule210 follower law. Neither the finite bank cardinality nor the rank determinant alone proves the prime-gap wall or a global absolute-shtuka construction.

## Three revived historical routes

- [October cut-vertex tournament transfer chain](https://github.com/eliottcassidy2000/math/commit/93231731e67cc8b3120462763f5e04da15472fb2) separates the coarser named blocks and their local path counts before gluing. Here the low subset is the coarse switching register, while physical site availability is a separate child condition.
- [June hexagonal covering line and minimal killer](https://github.com/eliottcassidy2000/math/commit/cfdf2752f5368d1d863080c358efdbfedeac44d4) seeks a minimal coverable core and a specific blocker; our mod-H pigeonhole obstruction is an exact dyadic case rather than a general lonely-runner claim.
- [July Fibonacci-box K4 Pythagorean matchings](https://github.com/eliottcassidy2000/math/commit/c348170fd7158ae032f137b281c82f9bdb1277ac) keeps opposite-parity strata and complementary matches. Here the admissible low/high complement is a balanced binary residue-tree pair, and the first separating bit is the decisive marked coordinate.
