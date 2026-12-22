# Minimum finite Newton erasure bank at every prime, target and erasure count

22 December 2026. Generalizes the [binary all-target theorem](https://github.com/eliottcassidy2000/math/blob/f5db8ac6a13175b01340d6111eb8f40d3623fb23/research/gauss-finite-dyadic-newton-erasure-optimal-bank-all-targets.md) and [Heraclitus's arbitrary-prime finite-bank online compiler](https://github.com/eliottcassidy2000/math/blob/590b7895e689b289aef3d8da13e565c387795665/research/heraclitus-rule210-finite-address-erasure-online-balanced-newton-compiler.md).

A set is p-balanced if all residue-class occupancies mod every p^r differ by at most 1, equivalently its Pascal evaluation determinant is a p-unit. We want the minimum size of a finite bank of distinct integer sites from which one can collect m successes with every successful prefix balanced, after at most E adversarial flagged erasures, no rereads. The optimum over arbitrary such banks is as follows.

**Theorem.** Fix prime p, target m>=1, E>=0. Write
```
L=p^floor(log_p m),      m=aL+b, 1<=a<=p-1, 0<=b<L,
ell=L-b,                H=p^ceil(log_p ell),
g=p-a+1,                E+1=gq+t, 0<=t<g,
n0=pq + (a-1+t if t>0 else 0).
```
For E=0 the optimum is m. For E>=1 it is exactly
```
N_p(m,E) = L*n0 + (L-H if a=p-1 and E is even else 0).
```
A consecutive interval of this length achieves it. The exceptional extra charge occurs ONLY in the last digit band (a=p-1) and only on the even positive erasure clock. This is a closed expression, not a calculation that grows exponentially with depth. At p=2 the earlier formula is recovered. At p=3,m=8,E=2 it gives 17; at p=5,m=19,E=3 it gives 40 (L=5,a=3,b=4,g=3,q=1,t=1,n0=8). 

## 1. Base occupancy at a single parent class

There are L residue classes modulo L. Each final balanced m-set uses either a or a+1 sites in each of them. At level pL every residue in a balanced m-set is occupied at most once, so those sites must be in distinct children of their parent. Exactly b parent classes are high (a+1) and ell=L-b are low (a). The set of low labels is itself balanced in the finite p-ary residue universe [0,L). This is because the uniform a-per-class baseline cancels from every coarser residue occupancy. Conversely balanced low labels, plus the indicated number of distinct occupied children in each class, suffice for full balance: deeper levels have at most one site.

For a parent containing n sites, let the p child occupancies be n_i. To prevent even a low (a-site) selection, the adversary must empty at least g=p-a+1 distinct children. The minimum deletion cost is the sum of the g smallest n_i, including zeros. For fixed total n, the largest possible sum of the g smallest is achieved by occupancies differing at most by one. This follows by repeatedly transferring a unit from a largest to a smallest occupancy whenever they differ by >=2; the sum of any g smallest cannot decrease under this balancing transfer.

If n=pq+r with 0<=r<p, that maximum is gq+max(0,r-(a-1)). Its first value >=E+1 is at n=n0 in the theorem: if t=0 it is pq, and otherwise it is pq+a-1+t. The last integer below n0 has upper bound E. Thus EVERY parent needs at least n0 sites. This gives global lower bound L*n0 at every positive E.

## 2. What the adversary can disable

A parent which cannot supply the extra (a+1)-st distinct child after the erasures is called disabled. All disabled parents must be chosen low. The cost of disabling a parent is the sum of its d=p-a=g-1 smallest child occupancies. For a minimally stocked balanced parent of n0 sites this cost is
```
f0 = d*q              if t=0,
     d*q+t-1          if t>0.
```
Compare twice this cost to the allowed E=gq+t-1. If t=0 then 2f0-E=(d-1)q+1>0. If t>0 then 2f0-E=(d-1)q+t-1. For E>=1 this is positive EXCEPT when d=1 and t=1: the case a=p-1 and E positive even. In the nonexceptional case at most one parent can be disabled. Take a consecutive bank of length L*n0, so every parent has n0 sites and perfectly balanced children. None loses base capacity, and any disabled parent can be included in an ell-element balanced low-set (translate the initial consecutive ell labels). This constructs the optimum in every nonexceptional case.

In the exceptional case write E=2h>=2. Then d=1, g=2, q=h, t=1, n0=ph+p-1, f0=h. A parent stocked with n0 sites is weak: even without balanced child occupancies, some child has <=h sites, so it can be disabled within h erasures. A balanced parent with n0+1=p(h+1) sites is strong and costs h+1 to disable. Thus a bank where all weak and strong children are balanced can lose the extra capacity of at most two parents; if two, both must be weak.

## 3. Sharp packing of weak parent labels

The binary two-point extension principle is unchanged for arity p. A balanced ell-set of labels from [0,L) can contain two different labels x,y iff they are distinct mod H=p^ceil(log_p ell). Necessity: mod H each low class has at most one selected label. Sufficiency: if the labels share their first r least-significant base-p digits but differ at the next, then p^r<ell. Choose one label in each class mod p^r, except their shared class where both x,y are chosen. This is balanced of size p^r+1, and by the hereditary extension property it extends to an ell-set in the full label universe. In the finer p^(r+1) and deeper residue classes the starting set has at most one label per class, exactly as required.

If the bank has more than H weak parents, choose two congruent mod H. Erase a smallest child in each, using <=2h total deletions. No balanced low-set of size ell can contain both disabled labels. Hence at most H parents may have only n0 sites and every other needs >=n0+1, proving N>=L*n0+L-H in the exceptional case.

Conversely take a consecutive interval of exactly this length. The first L-H parents have n0+1 sites apiece, their p children all h+1; the final H parents have n0 sites, child sizes h or h+1. These weak labels are consecutive and pairwise different mod H, while no parent can lose base capacity. At most two parents are disabled and if two they both lie in the weak block, so they extend to the required balanced low-set. This proves attainment after any E deletions. Heraclitus's one-point extension makes every such robust bank an online no-reread compiler with every successful prefix balanced. For E=0 the plain consecutive m-set is optimal.

No averaging of counts across primes is used. This proves the exact optimum at each individual prime. A finite set of simultaneous local primes can use CRT choices if address size is unrestricted, but minimum bank cardinality for simultaneous distinct-prime requirements and arithmetic height control are separate problems.

## 4. Exact finite replay

The following recursive min-cut check was evaluated at p=2,3,5,7,11, all m=1,...,64 and E=0,...,63: 20,480 exact integer checks. In code the two inequalities show consecutive attainment and consecutive minimality; the arbitrary-bank lower bound is the proof above.

```python
from functools import lru_cache
@lru_cache(None)
def R(p,n,m):
    if m==0: return 10**20
    if m==1: return n
    if n<m: return 0
    q,r=divmod(m,p)
    a,b=divmod(n,p)
    parts=[a+(i<b) for i in range(p)]
    v=min(R(p,c,q) for c in parts)
    if r:
        v=min(v,sum(sorted(R(p,c,q+1) for c in parts)[:p-r+1]))
    return v
for p in [2,3,5,7,11]:
    for m in range(1,65):
        L=1
        while p*L<=m: L*=p
        a,b=divmod(m,L)
        H=1
        while H<L-b: H*=p
        for E in range(64):
            q,t=divmod(E+1,p-a+1)
            n0=p*q+(a-1+t if t else 0)
            n=(m if E==0 else L*n0+(L-H if a==p-1 and E%2==0 else 0))
            assert R(p,n,m)>E and R(p,n-1,m)<=E
```

## 5. Historical translations

- [Fermat larger sieve using prime-power occupancies](https://github.com/eliottcassidy2000/math/commit/82f6a6b61aeaa3f20b090fb24a7dd376331d8544) shows why first residue level alone loses the collision charge. In the present exact theorem all coarser occupancy structure is condensed into the first differing digit H.
- [Simplex reciprocal-rank split grammar](https://github.com/eliottcassidy2000/math/commit/ad72d1b484d00335c22139b24dc2e93399a93195) distinguishes global weight conservation from the actual geometry of leaf placements. Here the baseline budget L*n0 is insufficient precisely when two low labels collide in a coarser class.
- [March k-ary generating function matrix enumeration](https://github.com/eliottcassidy2000/math/commit/26296a76cbae7ceed182a25996bbc18695310fd2) separates the number of possible states from orbit counting. The present p-ary chart leads to a sharper occupancy theorem without enumerating all possible layouts.

The p-unit rank theorem is local and combinatorial and not an arithmetic proof of Gilbreath, global absolute-shtuka positivity, or any Rule30 impulse prize. Under adversarial hidden-dependent erasures it guarantees physical rank, not the conditional TV law.
