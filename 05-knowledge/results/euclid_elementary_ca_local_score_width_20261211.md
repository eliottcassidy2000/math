# Twenty elementary rules expand every reduced cyclic score at full speed

2026-12-11. Extends the [Rule 30 endpoint criterion](euclid_rule30_s268_exact_histogram_horizon_20261211.md). A score is the sum of a local real potential over all cyclic translates, with reduced width measured on sufficiently large rings. Positive multiplicative scores reduce to sums by logs.

**Exact classification.** Among the 256 elementary cellular automata, the ones sending every nonconstant reduced width k to width k+2 in one step, and thus to k+2t after t steps, are
```
30 45 75 86 89 90 101 105 106 120 135 149 150 154 165 166 169 180 210 225
```
Equivalently, a rule is permutive in one extreme input and genuinely depends on the other extreme input (the finite classification verifies the converse). Rule 90 is included, so the property is not a complexity or randomness test.

## Proof of exhaustiveness

For widths k>=2 use the mixed endpoint difference at a specified interior word u of length k−2. Let L be the set of input pairs (a,b) for which the leftmost input flips F(.,a,b), and R the analogous set for which the rightmost input flips F(a,b,.). Use the four-state binary de Bruijn graph: (a,b) -> (b,c) has output label F(a,b,c). An outer mixed difference survives for interior u precisely if u labels a walk from L to R. In fact the two free outer inputs affect only the first and last outputs, respectively. If both flip, the lifted difference is the original difference up to sign; if one does not, it is zero. Thus every width k>=2 score grows by two exactly when all words of length k−2 occur on these walks. Necessity for each missing word follows by taking f to be the indicator of the single output word 1u1, whose mixed difference is supported on u. Width 1 is checked separately by the nonzero mixed difference of F at some fixed middle input. The [endpoint-matching lemma](euclid_rule30_s268_exact_histogram_horizon_20261211.md) transfers mixed differences to actual cyclic score width, not just representations using a particular potential.

To check all word lengths, determinize the four-state graph and search the at most 16 reachable subsets. The 20 survivors all have L or R full, with the opposite set nonempty. Permutivity on that side also proves word acceptance directly by solving the unknown interior backwards or forwards from a sensitive pair on the far side.

Rules 37, 91, 164 and 218 give the slowest first failures: all widths 1 through 8 gain two bits, but a width-9 potential does not. For 37 and 164 the shortest rejected interior word is 0010100, and for 91 and 218 it is 1001001. Hence testing only small windows can misclassify this property.

## Replay
```python
from collections import deque
good, longest = [], []
for rule in range(256):
    def f(a,b,c): return (rule >> (4*a+2*b+c)) & 1
    L = sum((f(0,a,b)!=f(1,a,b)) << (2*a+b) for a in range(2) for b in range(2))
    R = sum((f(a,b,0)!=f(a,b,1)) << (2*a+b) for a in range(2) for b in range(2))
    width1 = any(f(0,b,0)+f(1,b,1)!=f(0,b,1)+f(1,b,0) for b in range(2))
    queue = deque([(L,'')])
    seen = {L}
    bad = None
    while queue:
        S,w = queue.popleft()
        if not (S & R):
            bad = w
            break
        for v in range(2):
            T = 0
            for s in range(4):
                if S >> s & 1:
                    for c in range(2):
                        if f(s>>1,s&1,c)==v: T |= 1 << (2*(s&1)+c)
            if T not in seen:
                seen.add(T)
                queue.append((T,w+str(v)))
    criterion = (L == 15 and R != 0) or (R == 15 and L != 0)
    assert (bad is None and width1) == criterion
    if criterion: good.append(rule)
    if bad is not None and len(bad)>=7: longest.append((rule,bad))
assert good == [30,45,75,86,89,90,101,105,106,120,135,149,150,154,165,166,169,180,210,225]
assert longest == [(37,'0010100'),(91,'1001001'),(164,'0010100'),(218,'1001001')]
```
