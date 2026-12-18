# Mersenne packing trades: unrooted cycle winding and an integral position invariant
2026-12-18 — Fermat

The [all-odd-length inverse](https://github.com/eliottcassidy2000/math/blob/32d8bea04339cecf7fcd090ca56c4b4c18313ae1/research/tournament-mersenne-all-rainbow-leaves-closed-midpoint-formula.md) identifies maximum progression packings on one unit clock with cyclic orders of the m distinct step lengths 2^i, and the physical start of step 1. The [adjacent-trade law](https://github.com/eliottcassidy2000/math/blob/7bbba9d415ad11af52d10bfa9a0620d60f96d236/research/tournament-mersenne-adjacent-swap-exact-repair-distance.md) assigns a swap cost of 2^e−1 replacements, where e is the even member of the two cyclic exponent gaps. Here m≥3 is odd, N=2^m−1. We remove the artificial barrier at the pinned seam, but do NOT quotient physical translations. This extends the [based-order metric](https://github.com/eliottcassidy2000/math/blob/b96409b8c0a7b2f7ee1007224700569c335fc1d4/research/tournament-mersenne-based-swap-weighted-inversions.md).

## 1. Complete invariant for every proper move budget
Fix a cap 2^(2h)−1 for 0≤h<(m−1)/2. Define the forbidden graph G on exponent labels 0,…,m−1 with edges exactly the pairs whose even gap exceeds 2h. It contains the cycle C_m of consecutive exponent labels.

Let s_i∈Z/N be the physical start of step 2^i. Define unwrapped starts p_0=s_0 (any representative), and p_(i+1)=p_i+ the positive circular distance from s_i to s_(i+1) for i=0,…,m−2. All s_i are distinct. Define the integer winding data on each fixed directed forbidden edge a→b:
W_ab=floor((p_b−p_a)/N).
Define the marked height
χ=(Σ_(i=0)^(m−1) 2^i p_i)/N mod N.

**Theorem.** Components of the physical packing graph under capped adjacent rainbow swaps, including swaps across the original seam, are exactly the joint fibers of (W,χ). The graph of cyclic orders alone has components given by W; every one of these splits into exactly N disjoint physical copies. In particular there is no nonzero translation holonomy at any proper cap.

**Integrality.** Modulo N the starts are the cumulative sums of all earlier step lengths in the actual order, plus a common origin. Thus Σ2^i s_i≡Σ_{a<b}2^a2^b=N(N−1)/3≡0 mod N. The p_i differ from s_i by multiples of N, so the numerator defining χ is divisible by N. Replacing p_0 by p_0+N shifts all p_i by N and χ by N, harmless.

**Invariance.** A legal swap exchanges two adjacent intervals of respective lengths A and B, moving their starts by +B and −A in a continuous lift, with no other start displaced. A forbidden pair cannot cross. In particular consecutive exponent labels cannot cross, so the p_i can follow these continuous displacements (if the representative of p_0 wraps, all lifts shift together). The differences on forbidden edges never cross an integer multiple of N. Hence W is unchanged. The weighted sum of the two displacements is AB−BA=0, proving height invariance. Translating all starts by t changes χ by t mod N.

**Completeness.** Choose any cut in the circular order and orient each forbidden edge from earlier to later. A legal adjacent swap preserves this acyclic orientation unless the cut is moved; changing the cut by one step is exactly a source-to-sink flip. All linear extensions of a fixed acyclic orientation are connected by swaps of incomparable adjacent labels (these have no forbidden edge). Thus cyclic-order components equal the source/sink-flip classes of acyclic orientations of G.

For completeness, their exact invariant is the circulation of edge indicators on every graph cycle. Fix arbitrary edge reference directions a→b; x_ab=1 when a precedes b at the cut, otherwise 0. Moving the cut adds a vertex coboundary, so these circulations are invariant. Conversely if all circulations of x'−x vanish, write x'_ab−x_ab=f(b)−f(a) for an integer potential f, normalized min f=0. Along any current oriented edge u→v the potential is nonincreasing. A source of the induced orientation on the maximal positive potential level is therefore a source in the whole graph. Flip it, and reduce its potential by one. The difference relation remains true, and the nonnegative potential sum strictly decreases. This reaches x'. Each source flip is realized by putting that source first in a linear extension and moving the cut past it.

Writing p_i=s_i+N n_i with s_i represented in [0,N), we have W_ab=n_b−n_a−[s_b<s_a]=n_b−n_a+x_ab−1. Thus W gives exactly the circulations in a fixed gauge: the spanning path 0→1→…→m−1 has W=0, and all other edges complete cycles with this path. Equality of W gives a cyclic-order path of swaps by the preceding argument. Lift that path to the physical clock. Its endpoint has the desired cyclic order and some translation; since χ shifts by exactly that translation, equality of χ forces the desired physical start. This proves completeness.

## 2. Exact penultimate rung and Eulerian component sizes
At the largest proper cap h=(m−3)/2, G is precisely C_m. The only independent winding invariant is K=Σ positive circular distances(s_i,s_(i+1))/N with i cyclic; K=1,…,m−1. It counts the backward edges in the cyclic exponent cycle under a cut order. Anchor step 0 first. The remaining labels 1,…,m−1 can be permuted in any order, and K=1 plus the number of descents in their inverse permutation. Therefore the cyclic component K has Eulerian size A(m−1,K−1), and there are **N(m−1) physical components**: for each K, exactly N copies of that size.

Examples:
* m=3,N=7: 14 isolated packings.
* m=5,N=31: 124 components, 62 singleton and 62 of size 11.
* m=7,N=127: 762 components, 254 each of sizes 1,57,302.
* m=9,N=511: 4,088 components with each Eulerian size of the row for 8 appearing N times for each index (equal sizes aggregate).

At the full cap 2^(m−1)−1 every pair may swap. Cyclic orders are connected; translating the step-one interval all the way through every other interval returns the same cyclic order and shifts its physical start by N−1≡−1. Repeating gives all translations. Thus the sharp **per-move connectivity bottleneck is 2^(m−1)−1**, even when the seam is free. This statement is about adjacent rainbow trades, not arbitrary simultaneous changes of multiple triangles.

## 3. All cap finite replay
Direct BFS gave counts below; a separate scan of every state and legal adjacency checked (W,χ) invariant and found exactly the same number of distinct tuples.
| m | h | physical components |
|---|---:|---:|
|3|0,1|14,1|
|5|0,1,2|744,124,1|
|7|0,1,2,3|91440,22098,762,1|

For m=7,h=1 the component size histogram is {1:5842,2:5334,3:3556,4:3556,9:1778,15:1778,29:254}. These are finite labeled counts, not orbit counts under affine relabeling.

```python
from itertools import permutations
from collections import Counter
def invariant(m,o,z,h):
    N=2**m-1
    s=[0]*m
    t=z
    for i in o:
        s[i]=t%N
        t+=2**i
    p=[z]
    for i in range(m-1):
        p.append(p[-1]+(s[i+1]-s[i])%N)
    M=sum(2**i*p[i] for i in range(m))
    assert M%N==0
    W=tuple((p[b]-p[a])//N for a in range(m) for b in range(a+1,m)
            if (b-a if (b-a)%2==0 else m-b+a)>2*h)
    return W,(M//N)%N
def neighbors(m,o,z,h):
    N=2**m-1
    for i in range(m):
        j=(i+1)%m
        a,b=o[i],o[j]
        d=(b-a)%m
        e=d if d%2==0 else m-d
        if e>2*h: continue
        v=list(o)
        v[i],v[j]=b,a
        zz=(z+(2**b if a==0 else -2**a if b==0 else 0))%N
        k=v.index(0)
        yield tuple(v[k:]+v[:k]),zz
for m in (3,5,7):
    N=2**m-1
    states={( (0,)+o,z) for o in permutations(range(1,m)) for z in range(N)}
    for h in range((m+1)//2):
        unseen=set(states); comps=Counter(); keys=Counter()
        while unseen:
            q=unseen.pop(); stack=[q]; count=0
            K=invariant(m,*q,h) if 2*h<m-1 else None
            while stack:
                a=stack.pop(); count+=1
                if K is not None: assert invariant(m,*a,h)==K
                for b in neighbors(m,*a,h):
                    if b in unseen: unseen.remove(b); stack.append(b)
            comps[count]+=1; keys[K]+=1
        assert max(keys.values())==1
        print(m,h,sum(comps.values()),sorted(comps.items()))
```

## 4. Dictionary and next direction
A rooted permutation is not a circular geometry, and a circular order is not a physical lattice placement. The forbidden-edge circulation is the cohomological register of the former quotient; the integer χ is a translation-sensitive height of the latter. The two are jointly complete at every proper budget, not just sufficient. This is an elementary toy example of compatibility plus height (compare the local/global comparison requirements of the absolute-shtuka reconstruction), not an arithmetic Frobenius action or proof of an open problem. Collatz's signed modular tables similarly need an integer carry to distinguish physical meetings from congruent addresses; this theorem does not furnish descent.

Three prior archive strands, kept separate:
* [Sparse magic-square transversal Eulerian law](https://github.com/eliottcassidy2000/math/commit/8fe6fc5c037f810b26f7c8a614a6734e7c0b0f54): central Eulerian numbers occur there from counting equal sums of finite defects, here from inverse permutation descents. Same combinatorial polynomial, different measures.
* [Lonely Runner contact holonomy](https://github.com/eliottcassidy2000/math/commit/bb65aee2faa2981eff227e4369f8ab637ac33c82): a named cyclotomic moment repairs a lossy lag quotient in a bounded bank. Here the missing physical sidecar is an explicit integral height; it is complete, not a bounded statistical observation.
* [MRB complex phase versus Bott periodicity](https://github.com/eliottcassidy2000/math/commit/483d085b5612128b56dc3709eb84683354b95a2b): a scalar winding label is not a full octonionic clutching class. Here the cycle winding has a provably separate positional lift, and the full winding vector replaces a scalar away from the penultimate cap.
