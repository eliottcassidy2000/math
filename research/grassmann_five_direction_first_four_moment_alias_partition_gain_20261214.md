# A five-direction affine alias invisible to the first four moments

The [four-direction golden cross-ratio census](https://github.com/eliottcassidy2000/math/blob/e4f480fa1088714a08994d95f7f9facc52509c3a/research/grassmann_four_direction_cross_ratio_fourth_moment_20261214.md) finds direction sets with equal first three escape moments and a different fourth. This persists one order higher. Over \(\mathbb F_{23}\) compare the direction banks with forms
\[
 (x,y,x+y,x+3y,x+4y),\qquad (x,y,x+y,x+3y,x+7y).
\]
Choose each changed offset independently nonzero and normalize the first to 1. Let \(H_4(z),H_7(z)\) count the \(22^4\) offset charts by the correction to the baseline escape count \(5(23-5)=90\). Then
\[
 H_7(z)-H_4(z)=-2(z-1)^5.
\]
So the first four escape moments agree and the fifth factorial moment of the correction decreases by \(240/22^4\). The two direction banks cannot be projectively equivalent: the exact escape distribution is invariant under such equivalence. These are actual distance-five charts since \(23>2\cdot5\).

## What changes: one double pair, three single pairs, one untouched ray

For general \(d\), on each missing ray \(j\) let \(\rho_j\) be the partition of the other \(d-1\) line hits by equality of their nonzero coordinates. Its correction is \(d-1-|\rho_j|\). With \(w=z-1\), expand the weight \(z^{d-1-|\rho_j|}\) as a sum over refinements \(\pi_j\preceq\rho_j\). A block of size \(k\) in \(\pi_j\) has weight
\[
 C_k(z)=\sum_{b=1}^{k} {k\brace b}(-1)^{b-1}(b-1)!\,z^{k-b},
\]
where the bracket is a Stirling number of the second kind. This is Möbius inversion on set partitions: the interval from a partition with \(b\) blocks to its one-block merger has Möbius value \((-1)^{b-1}(b-1)!\), and intervals below the chosen partition factor over its blocks. Thus each marked equality partition has product weight over its blocks, independent of offsets. In this case \(C_1=1,\ C_2=w,\ C_3=w^2-w,\ C_4=w^3-4w^2+w\).

For each block, join its first line to every other line. A ray \(j\) with normal \((a_j,b_j)\) has direction vector \((-b_j,a_j)\). Equality of hits from lines \(i,k\) requires offset \(k\) to be \(D_{kj}/D_{ij}\) times offset \(i\), where \(D_{ij}=(a_i,b_i)\cdot(-b_j,a_j)\). Mark the graph edges with those ratios. Exactly as in the four-line gain chart, a choice of partitions is feasible iff the ratios multiply to 1 around every cycle. For \(c\) connected components (including isolated lines), the number of normalized charts is \(22^{c-1}\).

The exact tally below compares the two banks by \(c\) and the multiset of their five ray partition types. **Only one tally changes:** at \(c=1\) with types \(1111,112,112,112,22\), the first bank has 188 feasible choices and the second has 186. Their common weight is \(w^5\). This explains the moment cancellation without treating the line-pair marks independently or needing a scan over every offset chart.

## Replay of the complete partition-type tally

```python
from collections import Counter
from functools import lru_cache
q = 23
iv = [0] + [pow(x, -1, q) for x in range(1,q)]

@lru_cache(None)
def partitions(xs):
    if not xs: return ((),)
    first, *rest = xs
    out = []
    for part in partitions(tuple(rest)):
        out.append(((first,),) + part)
        for j, block in enumerate(part):
            out.append(part[:j] + ((first,) + block,) + part[j+1:])
    return tuple(out)

def components(E):
    adj = [[] for _ in range(5)]
    for a,b,g in E:
        adj[a].append((b,g))
        adj[b].append((a,iv[g]))
    value, c = [0]*5, 0
    for i in range(5):
        if value[i]: continue
        value[i], c = 1, c+1
        stack = [i]
        while stack:
            k = stack.pop()
            for l,g in adj[k]:
                w = value[k]*g % q
                if value[l] and value[l] != w: return 0
                if not value[l]:
                    value[l] = w
                    stack.append(l)
    return c

def tally(m):
    L = [(1,0),(0,1),(1,1),(1,3),(1,m)]
    opt = []
    for j,(a,b) in enumerate(L):
        D = [(-b*x+a*y)%q for x,y in L]
        bank = []
        for P in partitions(tuple(i for i in range(5) if i!=j)):
            E = tuple((s[0],k,D[k]*iv[D[s[0]]]%q)
                      for s in P for k in s[1:])
            bank.append((tuple(sorted(map(len,P))),E))
        opt.append(bank)
    T = Counter()
    def go(j,E,types,c):
        if j==5:
            T[c,tuple(sorted(types))] += 1
            return
        for t,F in opt[j]:
            n = components(E+F) if F else c
            if n: go(j+1,E+F,types+(t,),n)
    go(0,(),(),5)
    return T

a,b = tally(4),tally(7)
key = (1,((1,1,1,1),(1,1,2),(1,1,2),(1,1,2),(2,2)))
assert (a[key],b[key]) == (188,186)
assert {k:b[k]-a[k] for k in a.keys() | b.keys() if b[k]!=a[k]} == {key:-2}
```

Direct enumeration of the \(22^4\) normalized offset charts independently gave histograms
\((51959,89420,63866,23786,4771,448,6)\) and
\((51961,89410,63886,23766,4781,446,6)\) in increasing correction order.

Three archive moves: [base-five phase-cut gluing](https://github.com/eliottcassidy2000/math/blob/ba1ddfbf4fa86895bb3aebc255c961d81619210f/05-knowledge/results/base5_phase_cut_fractal_and_tensor_carry_20261209.md) separates a closed reassociation from the actual transport constraints; [Rule 30 six-bit compression](https://github.com/eliottcassidy2000/math/blob/ba1ddfbf4fa86895bb3aebc255c961d81619210f/05-knowledge/results/rule30_six_bit_optimal_context_compression_20261209.md) separates low-order responses from the first missing interaction; [Petersen–Singer marked holonomy](https://github.com/eliottcassidy2000/math/blob/ba1ddfbf4fa86895bb3aebc255c961d81619210f/research/petersen_singer_determinant_fermat_and_sierpinski_cell_weights_20261213.md) keeps cycle comparisons on the physical marked carrier rather than counting endpoints alone. The gain constraints here are a finite affine test, not evidence for an unproved arithmetic comparison.

### Independent replication at 37

The same type tally produces two more first-four-moment pairs over \(\mathbb F_{37}\), using banks \((x,y,x+y,x+\lambda y,x+\mu y)\):

- \((\lambda,\mu)=(3,15)\) versus \((4,17)\): only the connected \(1111,112,112,112,22\) tally changes, this time from **138 to 140**. The second-minus-first difference is \(2(z-1)^5\), the same magnitude as at 23 with opposite sign.
- \((4,5)\) versus \((5,8)\): three connected types change by \(-4\) each: \(1111,1111,112,22,22\), \(1111,112,112,112,22\), and \(112,112,112,112,112\). Each has weight \((z-1)^5\), so the difference is \(-12(z-1)^5\). Here three distinct local partition signatures cooperate instead of one signature moving alone.

To replay, set \(q=37\), replace \((3,m)\) in the displayed normal list by \((\lambda,\mu)\), and take the indicated tally differences. Both comparisons were also checked by independently enumerating the \(36^4\) normalized offset charts. Thus the fifth-moment phenomenon is not exclusive to field 23, nor to a single kind of disappearing marked arrangement.
