# The exact projective balance and symmetry prices for tournament triangle probes

Keep the six-vertex switching-state model and independently failing copies from the [unrestricted budget](./projective-plane-tournament-triangle-all-copy-distances.md). Fix the two shores: ten projective-plane faces F and ten nonfaces N. Equal numbers of reads on the two shores is not the same as relabeling-equivariance.

The equal-shore minimum at d=1,2,3 is 10,12,18. For all d≥4 it is 5d+(d mod 2), except that d≡2 mod 4 costs exactly two more. Keeping every projective-plane automorphism instead costs 10 max(ceil(d/2), 2 ceil(d/10)). Keeping also a relabeling swapping F and N costs 20 ceil(d/4).

## The projective parity obstruction

Both shore indicator functions are themselves attainable full triangle difference words. The all-N word is the nonzero word vanishing on F by the rank-nine face argument. Adding the all-triangle word (flip all arcs from the reference) gives the all-F word. Therefore the parity of the number of reads in either shore is a binary linear combination of the edge multiplicities. A bank achieving exactly 5d at even d has every edge multiplicity equal to d, forcing both shore sizes even. At d≡2 mod 4 equal shores would have odd size 5d/2. The next possible balanced total is 5d+2.

There is an alternate projective design F' obtained by exchanging vertices 0 and 1 in F; its intersection with F has size six. Add triangles 012 and 014, both outside both designs. The resulting twelve-read residual has six reads on each shore and distance two: nonzero syndromes on F' already have even weight, and the unique F'-blind bit is read by both extras. This attains 12 at d=2 and supplies the residual for all d≡2 mod 4.

## Matching upper bounds for the other residues

A full bank of twenty adds distance four and is balanced. At d=1 the ten triangles through one vertex include five from each shore and read a full basis. At d=3 eighteen distinct reads work by omitting one disjoint face and nonface, as in the [distinct-read result](./projective-plane-tournament-triangle-one-error-bank.md).

For distance 4q+1 with q≥1, use q full banks plus the six balanced cover triangles 015,025,034,123,124,345. The cover touches every edge and thus raises every weight-four word by at least one; other words start at weight at least six. For 4q+3 with q≥1 use q full banks plus the following sixteen-read residual:

    014 015 015 023 024 025 034 035
    123 123 124 134 145 235 245 345

It has eight reads on each shore. Every edge is touched at least three times, and direct evaluation gives residual distance two, sufficient to make every weight-six word safe when q=1. For q≥2 the starting weight six times q already suffices for all nonsingleton words. This closes every d≥4.

To rule out sixteen balanced reads at d=3, equality in the vertex-degree parity bound forces edge multiplicity four on one perfect matching and three elsewhere. The following replay specifies the entire finite check, also verifying the sixteen-read residual. Here vertex 5 has link 0,1,2,3,4 in F.

```python
from itertools import combinations
from collections import Counter

edges = list(combinations(range(6), 2))
tri = list(combinations(range(6), 3))
F = {tuple(sorted(t)) for i in range(5) for t in
     ((i,(i+1)%5,5), (i,(i+1)%5,(i+3)%5))}
uses = [tuple(edges.index(e) for e in combinations(t,2)) for t in tri]
free = [e for e in edges if 0 not in e]
masks = [sum(1<<i for i,e in enumerate(free) if set(e)<=set(t)) for t in tri]
words = [tuple((x&m).bit_count()%2 for m in masks) for x in range(1,1024)]
def dist(bank):
    return min(sum(w[j] for j in bank) for w in words)
hist = Counter()
for M in combinations(range(15),3):
    if len({v for j in M for v in edges[j]}) != 6:
        continue
    need = [3+(i in M) for i in range(15)]
    def walk(start, seq, f):
        if f > 8 or f + 16-len(seq) < 8:
            return
        if len(seq)==16:
            assert not any(need)
            hist[dist(seq)] += 1
            return
        if any(n and not any(i in a for a in uses[start:])
               for i,n in enumerate(need)):
            return
        for j in range(start,20):
            if all(need[i] for i in uses[j]):
                for i in uses[j]: need[i] -= 1
                walk(j, seq+[j], f+(tri[j] in F))
                for i in uses[j]: need[i] += 1
    walk(0,[],0)
assert hist == {2:30}
bank = "014 015 015 023 024 025 034 035 123 123 124 134 145 235 245 345".split()
assert dist([tri.index(tuple(map(int,t))) for t in bank]) == 2
```

## When relabelings actually permute the read addresses

Projective-plane automorphisms act transitively on F and on N, so invariance means constant multiplicities a on F and b on N. A single-edge flip gives distance 2(a+b), and the two shore indicator words give 10a and 10b. Every other nonzero word has positive even weight on each shore (each edge belongs to two triangles there), so it cannot improve on any of those three bounds. The exact distance is min(2(a+b),10a,10b). Minimize 10(a+b) under these constraints for the stated formula. Any relabeling interchanging the shores forces a=b, leaving full twenty-read layers. In contrast, equal shore sizes alone only constrain the total number of reads, allowing the sparse residuals above.
