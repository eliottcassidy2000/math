# Paley guard costs: the arc-transitive law and exact small alphabet tests

The [Paley(7) guard theorem](https://github.com/eliottcassidy2000/each-problem/blob/65ca3bd2aa32ef27c6c4448d0d98d033d95b8d38/erdos-600/paley-seven-feedback-guards-exact-degree.md) determines ⌈q/3⌉ via three feedback sets. In general the [one-guard feedback packing](https://github.com/eliottcassidy2000/math/blob/4de410e0c3c739326d73ca9f624009ea6d42add0/research/erdos600_norm_palette_guarded_dependency_feedback_packing_20261214.md) on an arc-transitive digraph has asymptotic degree ratio **τ/m**, where τ is its minimum feedback arc set size and m its arc count. Large Paley tournaments have ratio tending to 1/2, not 1/3.

## Arc transitivity prices every arrow equally

Every guard value removes at least τ arrows and each arrow can be removed in at most d fibers, so d≥ceil(qτ/m). In an arc-transitive graph, the random automorphism image of any minimum feedback set uses each arrow with exactly probability τ/m. Consequently the fractional optimum is τ/m. More discretely the orbit (or automorphism group with repetitions) is a balanced finite schedule: if its size is g, every arrow occurs in exactly gτ/m of its sets. Repeat complete schedules, and handle the remaining fewer than g positions by any admissible assignment. This gives d=qτ/m+O_D(1) for a fixed digraph, and equality when q is a multiple of a balanced schedule length. For Paley(p) with p≡3 mod 4 the affine maps x↦ax+b with a a nonzero square act regularly on ordered arcs, giving schedule length m=p(p−1)/2. Guard alphabet size q is distinct from the Paley prime p. A balanced schedule whose length is not a field size may still be concatenated as a combinatorial block of a longer schedule.

## Large Paley banks approach the universal half threshold

Use the real skew matrix K_xy=χ(y−x), with χ the Legendre symbol. Its row inner products give KKᵀ=pI−J. The diagonal is p−1; for x≠y the substitution u=(z−x)/(z−y), away from z=y, turns the inner product into Σ_(u≠1)χ(u)=−1. Hence any cross block of disjoint vertex sets A,B has signed arc imbalance at most √p·√(|A||B|). In an arbitrary total order split into consecutive halves recursively. At each level the sum of the cross bounds is at most p^(3/2)/2, and only ceil(log₂p) levels are needed. Thus the forward-minus-backward imbalance of any order is at most p^(3/2) ceil(log₂p)/2. Backward arcs of an order are a feedback set; conversely any feedback set contains the backward arcs of a topological order of its complement. It follows that

    1/2 − sqrt(p) ceil(log₂ p)/(2(p−1)) ≤ τ/m ≤ 1/2.

The upper bound uses reversing an order. In particular the *limiting guard coefficient* for the family of Paley tournaments tends to 1/2. The limits are meant as stated: first characterize each finite bank’s ratio, then take p large; no uniform remainder in q is needed.

## Exact feedback costs and finite witnesses at p=11

A subset dynamic program puts τ(3)=1, τ(7)=7, τ(11)=20, τ(19)=64, τ(23)=92. This is exact finite arithmetic, not a formula for other p. When a last vertex v is appended to the ordered subset U\{v}, the new backward arcs are just v's outneighbors in U\{v}; minimizing the resulting count over v is the recurrence. In particular for Paley(11) the lower bound is ceil(4q/11). It is attained for every field size q≤9 (q=2,3,4 trivially by balancing any order and its reverse; the remaining cases are certified below). No exact assertion at q=11 or at all field sizes is made.

Here are explicit orders, with a denoting vertex 10. Each line consists of q orders, and their backward arc sets use each arc at most ceil(4q/11) times:

~~~
5: 23715a86049 86091a34275 7a480912536 260459a3781 5931647a820
7: 6a427059381 715a3860492 34586971a20 582697a0314 9a203147586 09314275a86 81260459a37
8: 3167a045892 49715a23860 86091a42537 475891a2603 92705316a48 a3826701459 8031425697a 256a0934781
9: 16a42705389 759a8203164 8609314275a 705931a4826 a2378016459 604593781a2 1586a049237 49275a03816 348125697a0
~~~

A short independent replay for both the feedback counts and the finite witnesses:

~~~python
def paley(p):
    R = {i*i % p for i in range(1,(p+1)//2)}
    arcs = [(i,j) for i in range(p) for j in range(p) if (j-i)%p in R]
    out = [sum(1<<j for i,j in arcs if i==v) for v in range(p)]
    return arcs,out

def min_feedback(p):
    _,out=paley(p)
    f=bytearray(1<<p)
    for U in range(1,1<<p):
        k=U
        b=255
        while k:
            bit=k&-k
            v=bit.bit_length()-1
            b=min(b, f[U^bit]+((U^bit)&out[v]).bit_count())
            k^=bit
        f[U]=b
    return f[-1]

def verify_orders(line):
    from collections import Counter
    q_s,*orders=line.replace(':',' ').split()
    q=int(q_s)
    assert len(orders)==q
    arcs,_=paley(11)
    C=Counter()
    for order in orders:
        assert sorted(order)==list('0123456789a')
        rank={int(c,16):i for i,c in enumerate(order)}
        C.update((u,v) for u,v in arcs if rank[u]>rank[v])
    assert max(C.values())==(4*q+10)//11
~~~

The recurrence and witnesses concern the one-guard auxiliary palette, not the unrestricted Erdős #600 gap.
