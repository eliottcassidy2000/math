# Mixed endpoint ledgers through depth 14

In the synthetic real cap model, let d_L,d_R be the two base endpoint distances to {0,M}, and let δ=M−apex. Combining [Kaczynski's valid upper/lower loss ledgers](https://github.com/eliottcassidy2000/math/blob/f75903a9f0dd502d29c94b5e3cd5ec22a5d37c31/research/gilbreath-two-sided-loss-ledgers-depth-thirteen.md) gives:
```
depth   bound on min(d_L,d_R)/δ (δ>0)
12      1295/46
13      6160/137
14      8253/115
```
The first two improve 455/16 and 5488/121 respectively. These are certified bounds, not sharpness claims or prime-gap results.

## Combining without mixing the loss vector

Each permitted choice of a lower form gives a valid upper form at *each* endpoint. For a fixed marked reverse path w, run several deterministic lower-form selectors. Pick the left form from one run and the right form from another. These two inequalities remain valid together, since both are evaluated on the very same actual loss vector. This is not a coordinatewise combination of lower forms. In particular, the known cap bits need not match between the runs: each certified bit was inferred on the same physical cone independently.

For a selected pair, map the loss simplex to endpoint coordinates. The image is the convex hull of the column pairs, and the maximum of min(x,y) is found at a vertex or at a crossing of the diagonal. Trying all pairs of runs then taking the smallest resulting upper bound is valid without having to solve the stronger simultaneous-envelope problem. Use T=36,40,80 respectively for depth 12,13,14. When δ≥M/T use M/2 to get a bound of T/2. Otherwise both ledgers' cap-bit tests are valid by the source proof.

## Reproducible overlay

Take the pinned Python replay above and change `def pairs(w,T)` to `def pairs(w,T,score)`. Insert `def pick(*forms): return max(forms,key=score)` inside this function, leaving every other arrow unchanged. Replace its driver with:
```python
scores = [
    lambda v: sum(x*abs(x) for x in v),
    sum, max, min,
    lambda v: sum((i+1)*x for i,x in enumerate(v)),
    lambda v: sum((len(v)-i)*x for i,x in enumerate(v)),
    lambda v: sum(x**3 for x in v),
]

def hull(V):
    ans = F(0)
    for x,y in V:
        ans = max(ans,min(x,y))
        for z,v in V:
            if (x-y)*(z-v)<0:
                ans = max(ans,F(x*(v-z)+z*(x-y),x-y-z+v))
    return ans

def mixed(n,T):
    ans=F(T,2)
    for tail in product((0,1),repeat=n-1):
        w=(0,)+tail
        V0=pairs(w,T,scores[0])
        if hull(V0)<=ans:
            continue
        VV=[pairs(w,T,s) for s in scores]
        ans=max(ans,min(hull(list(zip(
            (x for x,_ in vl),(y for _,y in vr)
        ))) for vl in VV for vr in VV))
    return ans

assert [mixed(n,T) for n,T in ((12,36),(13,40),(14,80))] == [
    F(1295,46),F(6160,137),F(8253,115)]
```
The skip is safe: the first run is included in the product bank, and ans is nondecreasing. Reflecting the cone interchanges endpoints and permits the fixed initial turn 0. All numerical tests compare rational numbers, deliberately keeping the paired forms' common coordinates.

Archive crosswalk: [the rooted gluing atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/main/cards/kaczynski-observation-gluing-atlas.md) attaches a report to its actual state; [the marked comparison receipt](https://github.com/eliottcassidy2000/math/commit/4a4913a5531c24b8aa9029a97034142a98e39cfb) suggests retaining the two endpoint identities; [finite witness banks](https://github.com/eliottcassidy2000/math/commit/6084f3b0f7c77b1e89286fcffa84c32f995aa89d) motivate comparing a bounded family rather than committing to a single lower form everywhere.
