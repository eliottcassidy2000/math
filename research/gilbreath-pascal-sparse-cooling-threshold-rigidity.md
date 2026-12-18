# All optimal sparse Pascal faults at the first budget of each rate

In [Heraclitus's protected-prefix spike model](https://github.com/eliottcassidy2000/math/blob/7912fea01b497f08c07f931415e298dc7f9a7fdb/research/heraclitus-gilbreath-sparse-gate-protected-prefix-sharp-cooling.md), the step (1+2^(-d))/3 first occurs with 2^d−1 gate faults, when d≤k−h. At this first budget the optimal gate fault sets are exactly the nonempty subsets of d chosen high binary coordinates. Thus there are exactly binom(k−h,d) choices. The gate rate lower-bounds the loss for any binary tail, and the copied tail attains it.

**Equality theorem.** A multilinear F₂ polynomial Q in k bits with Q(0)=1, at most 2^d monomials, and evaluation weight 2^(k−d) must be a product of d distinct (1+t_i). The converse is immediate.

Use Heraclitus's sparse weight bound throughout: a polynomial of constant term 1 and m terms has weight at least 2^(k−floor(log₂ m)). In particular Q uses exactly 2^d terms. Induct on k; d=0 is immediate. Write Q=A+tB, so its weight is wt(A)+wt(A+B). If B(0)=0, both slices A and A+B have constant term 1 and at most 2^d terms. When d=k, their two positive weights already forbid equality. Otherwise each slice contributes at least 2^(k−1−d). If A has fewer than 2^d terms its weight alone is at least twice this bound, preventing equality. Thus B=0 and induction applies. If B(0)=1, wt(Q)≥max(wt(A),wt(B)) by the binary Hamming triangle inequality. Both have constant term 1, and their term counts sum to 2^d. If either has fewer than 2^(d−1) terms its weight exceeds the target. Hence each has exactly 2^(d−1) terms and weight at least 2^(k−d). Equality forces A+B=0, so Q=(1+t)A, completing the induction.

The Lucas fault polynomial is F=1+Q; its monomials are exactly the flipped inputs. Any chosen low coordinate would introduce its singleton in the protected prefix and hence is forbidden. Conversely every high-coordinate choice works. Above the first budget, equality need not be rigid: Q=1+t₁+t₂ has half weight but is not a one-coordinate product.

**Exact replay.** Exhaustive coefficient masks through k=4 give the Pascal rows for the respective equality counts.
```python
from math import comb
for k in range(5):
    P=1<<k
    counts=[0]*(k+1)
    for mask in range(1,1<<P,2):
        m=mask.bit_count()
        if m & (m-1): continue
        q=[(mask>>i)&1 for i in range(P)]
        for bit in range(k):
            for i in range(P):
                if i>>bit&1: q[i]^=q[i^(1<<bit)]
        if sum(q)==P//m: counts[m.bit_length()-1]+=1
    assert counts==[comb(k,d) for d in range(k+1)]
```

Scope: sharp equality in a synthetic protected-gate model; the actual prime-gap wall remains open.
