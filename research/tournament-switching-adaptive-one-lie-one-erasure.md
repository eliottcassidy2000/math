# One lie plus one erasure: exact fifteen adaptive triangle reads

The [six-vertex switching observer](./tournament-switching-adaptive-triangle-one-lie-and-erasures.md) for all 1,024 states needs exactly **15** reads for one false answer and one flagged erasure on the same transcript. No triangle is queried twice. The fixed bank needs all **20** triangles, since deleting any address lowers some single-edge difference below distance four.

Erase the first query. The remaining tree must handle one lie, requiring fourteen binary answers by the transcript count (indeed this lower bound allows arbitrary binary questions). Thus fifteen is necessary.

## Certificate and normalized histories

Represent a switching state by its edge mask on vertices 1 through 5 after zeroing the five anchor edges at 0. A newly independent successful read is stored together with its observed value. When a subsequent query is dependent, branch on its disagreement with the prediction from stored values. Independent reads take the same continuation for either bit: adding a linear functional with prescribed evaluation on the new independent row and zero on previous rows translates the two histories into one another. For decoding, keep the independent observed values and solve the final basis measurements with the unique surviving correction.

At each normalized history A is either zero or one: the existence of a state class compatible with zero lies. B is the set of basis addresses at which the true basis value differs by one, among classes compatible with exactly one lie. Include a special symbol −1 for a one-lie class agreeing with the observed basis (the false answer was dependent). In all cases each class represents uniformly 2^(10−rank) states. The checker uses the following transitions:

- An independent success retains A and B, and adds the new address to B if A survives (a lie at this new address).
- A dependent success either removes incompatible basis corrections or, on discrepancy, moves the zero-lie class to B with symbol −1.
- An erasure changes no class; it uses the named address and spends the erasure allowance.

The compact tree below gives a certificate; no optimization search is needed to verify it. Nodes are [address,1,success,erasure] for independent rows, and [address,0,match,mismatch,erasure] for dependent rows. Unreachable branches are ignored; each reachable leaf has rank ten and exactly one surviving correction.

```python
from itertools import combinations
T = list(combinations(range(6),3))
E = list(combinations(range(1,6),2))
masks = [sum(1<<i for i,e in enumerate(E) if set(e)<=set(t)) for t in T]
tree = [0,1,[6,1,[12,1,[18,1,[1,1,[7,1,[13,1,[19,1,[4,1,[14,1,[16,0,[2,0,[3,0,[],[8,0,[],[],[9,0,[],[],[]]],[8,0,[],[9,0,[],[],[]],[]]],[5,0,[11,0,[],[],[15,0,[],[],[]]],[],[9,0,[11,0,[],[],[]],[],[]]],[9,0,[11,0,[],[15,0,[],[],[]],[]],[3,0,[5,0,[],[],[]],[],[]],[]]],[8,0,[5,0,[10,0,[],[],[17,0,[],[],[]]],[9,0,[],[],[15,0,[],[],[]]],[11,0,[10,0,[],[],[]],[9,0,[],[],[]],[]]],[3,0,[2,0,[],[],[10,0,[],[],[]]],[10,0,[],[],[11,0,[],[],[]]],[10,0,[15,0,[],[],[]],[2,0,[],[],[]],[]]],[11,0,[5,0,[10,0,[],[],[]],[2,0,[],[],[]],[]],[15,0,[3,0,[],[],[]],[17,0,[],[],[]],[]],[]]],[9,0,[11,0,[10,0,[],[17,0,[],[],[]],[]],[2,0,[5,0,[],[],[]],[],[]],[]],[17,0,[5,0,[3,0,[],[],[]],[2,0,[],[],[]],[]],[3,0,[2,0,[],[],[]],[10,0,[],[],[]],[]],[]],[]]],[9,1,[11,0,[17,0,[3,0,[],[15,0,[],[],[]],[]],[8,0,[10,0,[],[],[]],[],[]],[]],[16,0,[2,0,[3,0,[],[],[]],[10,0,[],[],[]],[]],[8,0,[3,0,[],[],[]],[2,0,[],[],[]],[]],[]],[]],[]]],[8,1,[15,0,[5,0,[10,1,[16,0,[],[17,0,[],[],[]],[]],[]],[2,0,[11,0,[10,1,[],[]],[10,1,[],[]],[]],[9,0,[],[10,1,[],[]],[]],[]],[]],[10,1,[17,0,[11,0,[3,0,[],[],[]],[2,0,[],[],[]],[]],[3,0,[2,0,[],[],[]],[5,0,[],[],[]],[]],[]],[]],[]],[]]],[8,1,[9,1,[15,0,[4,1,[16,0,[14,0,[],[17,0,[],[],[]],[]],[5,0,[10,0,[],[],[]],[],[]],[]],[]],[14,0,[2,0,[5,0,[4,1,[],[]],[4,1,[],[]],[]],[4,1,[16,0,[],[],[]],[]],[]],[4,1,[10,0,[5,0,[],[],[]],[2,0,[],[],[]],[]],[]],[]],[]],[]],[]]],[19,1,[2,1,[8,1,[15,0,[4,1,[10,0,[5,0,[],[11,0,[],[],[]],[]],[14,0,[16,0,[],[],[]],[],[]],[]],[]],[5,0,[3,0,[11,0,[4,1,[],[]],[4,1,[],[]],[]],[11,0,[4,1,[],[]],[4,1,[],[]],[]],[]],[14,0,[4,1,[16,0,[],[],[]],[]],[3,0,[4,1,[],[]],[4,1,[],[]],[]],[]],[]],[]],[]],[]],[]]],[13,1,[19,1,[2,1,[8,1,[5,0,[3,0,[4,1,[10,0,[],[16,0,[],[],[]],[]],[]],[11,0,[14,0,[4,1,[],[]],[4,1,[],[]],[]],[14,0,[],[4,1,[],[]],[]],[]],[]],[4,1,[16,0,[11,0,[9,0,[],[],[]],[10,0,[],[],[]],[]],[9,0,[3,0,[],[],[]],[14,0,[],[],[]],[]],[]],[]],[]],[]],[]],[]],[]]],[7,1,[13,1,[19,1,[2,1,[8,1,[15,0,[4,1,[10,0,[5,0,[],[11,0,[],[],[]],[]],[14,0,[16,0,[],[],[]],[],[]],[]],[]],[5,0,[3,0,[11,0,[4,1,[],[]],[4,1,[],[]],[]],[11,0,[4,1,[],[]],[4,1,[],[]],[]],[]],[4,1,[17,0,[10,0,[],[],[]],[3,0,[],[],[]],[]],[]],[]],[]],[]],[]],[]],[]],[]]],[1,1,[7,1,[13,1,[19,1,[8,1,[16,1,[11,1,[17,0,[9,0,[3,0,[],[14,0,[],[],[]],[]],[2,0,[15,0,[],[],[]],[],[]],[]],[5,0,[14,0,[4,0,[],[],[]],[3,0,[],[],[]],[]],[2,0,[3,0,[],[],[]],[10,0,[],[],[]],[]],[]],[]],[]],[]],[]],[]],[]],[]],[]]],[18,1,[1,1,[7,1,[13,1,[19,1,[8,1,[14,1,[10,1,[16,0,[2,0,[3,0,[],[15,0,[],[],[]],[]],[5,0,[11,0,[],[],[]],[],[]],[]],[5,0,[11,0,[4,0,[],[],[]],[2,0,[],[],[]],[]],[9,0,[17,0,[],[],[]],[3,0,[],[],[]],[]],[]],[]],[]],[]],[]],[]],[]],[]],[]],[]]],[12,1,[18,1,[1,1,[7,1,[13,1,[19,1,[8,1,[14,1,[4,1,[16,0,[2,0,[3,0,[],[9,0,[],[],[]],[]],[5,0,[11,0,[],[],[]],[],[]],[]],[11,0,[5,0,[10,0,[],[],[]],[2,0,[],[],[]],[]],[15,0,[17,0,[],[],[]],[3,0,[],[],[]],[]],[]],[]],[]],[]],[]],[]],[]],[]],[]],[]],[]]],[6,1,[12,1,[18,1,[1,1,[7,1,[13,1,[19,1,[8,1,[3,1,[10,1,[16,0,[2,0,[4,0,[],[5,0,[],[],[]],[]],[5,0,[11,0,[],[],[]],[],[]],[]],[4,0,[9,0,[5,0,[],[],[]],[14,0,[],[],[]],[]],[14,0,[11,0,[],[],[]],[2,0,[],[],[]],[]],[]],[]],[]],[]],[]],[]],[]],[]],[]],[]],[]],[]]]
leaves = 0
peak = 0
def verify(node, basis, used, a, b, e, depth):
    global leaves, peak
    if not (a or b): return
    if not node:
        assert len(basis)==10 and a+len(b)==1
        leaves += 1
        peak = max(peak,depth)
        return
    i, independent, *children = node
    assert i not in used
    span = {0: frozenset()}
    for j in basis:
        span.update({x^masks[j]:s|{j} for x,s in list(span.items())})
    direction = span.get(masks[i])
    assert independent == (direction is None)
    u = used|{i}
    if independent:
        verify(children[0], basis+[i], u, a, b|({i} if a else set()), e, depth+1)
    else:
        verify(children[0], basis, u, a, b-direction, e, depth+1)
        verify(children[1], basis, u, 0, (b&direction)|({-1} if a else set()), e, depth+1)
    if e: verify(children[-1], basis, u, a, b, 0, depth+1)
verify(tree, [], set(), 1, set(), 1, 0)
assert (leaves,peak)==(208,15)
```

The erasure here is a flagged missing report at a known address, not disappearance of the address or a bad underlying edge sensor. A single-edge difference is visible on four triangle addresses, so any no-repeat bank, even with feedback, fails once weighted fault demand 2t+e reaches four: distribute the visible disagreements between the two possible lie histories after using the erasures. This closes the mixed no-repeat frontier for this triangle carrier.
