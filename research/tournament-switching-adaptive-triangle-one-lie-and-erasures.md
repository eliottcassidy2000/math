# Feedback saves tournament triangle reports

For the six-vertex switching quotient, use only physical triangle parities and never query one triangle twice on a branch. A report fault alters an answer, not the underlying tournament or stored edge mask. The [fixed-bank results](./projective-plane-tournament-triangle-all-copy-distances.md) give comparison baselines. With one arbitrary lie and no erasures, the exact adaptive budget is **14** versus **16** fixed. With zero lies and e=1,2,3 flagged erasures, the exact adaptive budgets are **11, 12, 13** versus **12, 16, 20** fixed. Four erasures cannot be corrected without repeating triangle addresses.

## Flagged erasures

There are 2^10 switching states. Spending e erasures first leaves at least ten ordinary binary answers to obtain. For the matching upper bound, ask a never-used triangle outside the linear span of the successful reads until obtaining rank ten. If rank is still deficient, some nonzero switching difference annihilates all successful reads. At least four triangle addresses see it, because the full bank has distance four. With at most three erasures, one of those addresses is unqueried and available. Four erasures defeat any no-repeat tree by erasing exactly the four addresses seeing a chosen single-edge change, so those two inputs produce an identical transcript. The adaptive rank argument applies to any binary linear bank of dimension k and full distance D: k+e reads suffice and are necessary for any e<D.

## One lie

A depth-h adaptive tree requires 2^10(h+1) ≤ 2^h, which rules out h=13. To apply the ordinary transcript count to early stopping, pad every leaf deterministically to depth h with arbitrary binary questions. For each input the honest transcript and the transcripts first lying at each of h positions are distinct; transcripts for different inputs must be disjoint, since even their prefixes before padding already determine the input. Thus the bound does not assume fixed queries.

For the upper bound use the ten basis triangles indexed below. Each later decision asks one named triangle and branches on the discrepancy between its answer and the prediction from the received basis word. A leaf recovers the unique state differing in at most one logged answer. The verifier checks the coordinate table using ordinary anchored graph masks, verifies the basis, and replays all 15,360 input/no-lie-or-lie-position combinations. The tree queries at most fourteen triangles and none are repeated on a branch.

```python
from itertools import combinations
T = list(combinations(range(6), 3))
E = list(combinations(range(1,6), 2))
basis = [1,2,3,4,6,7,8,9,10,11]
span = [265,1,2,4,8,779,16,32,64,128,256,512,285,35,69,134,803,88,923,224]
tree = [18,[14,[13,[],[16,[],[]]],[12,[17,[],[]],[]]],[12,[5,[15,[],[]],[13,[],[]]],[16,[0,[],[]],[13,[],[]]]]]
anch = [sum(1<<i for i,e in enumerate(E) if set(e)<=set(t)) for t in T]
for i, form in enumerate(span):
    pred = 0
    for j in range(10):
        if form>>j&1:
            pred ^= anch[basis[j]]
    assert pred == anch[i]
def parity(x): return x.bit_count() & 1
assert len({sum(parity(anch[u]&x)<<i for i,u in enumerate(basis))
            for x in range(1024)}) == 1024

peak = 0
for state in range(1024):
    for lie in range(-1,14):
        log = []
        def read(i):
            assert all(j!=i for j,b in log)
            ans = parity(span[i]&state) ^ (len(log)==lie)
            log.append((i,ans))
            return ans
        word = sum(read(u)<<i for i,u in enumerate(basis))
        node = tree
        while node:
            u = node[0]
            node = node[1+(read(u)^parity(word&span[u]))]
        options = [word] + [word^(1<<i) for i in range(10)]
        assert [v for v in options if
                sum(parity(span[i]&v)^ans for i,ans in log)<=1] == [state]
        peak = max(peak,len(log))
assert peak == 14
```

A count on the ten projective faces is a different identification task; here all 1,024 switching states are possible. The mixed lie-and-erasure ladder is not determined by these separate endpoints.
