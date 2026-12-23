# Ferrers nearest-repair rank histogram and exact blowup rounding
Rotation 88/223, 000062 tree 2f4d7dae703ee327df4de8b7df0e0df4db2c78b4. Source title emphasizes rounding; the following is an entirely separate combinatorial rounding problem.

## Exact rounding theorem
Let A be any m by n binary matrix. Replace each vertex (row or column) by k identical clones, producing A⊗J_k. The Ferrers edit distance satisfies D(A⊗J_k)=k² D(A). Furthermore the **minimum rank of a nearest Ferrers repair over any field is invariant under this blowup**, and all optimal repairs have a rank bounded independently of k, at most floor((m+n)/2+mn/4).

Proof: Lift an optimal repair of A to obtain the upper bound. Independently choose uniformly one clone of each row and of each column in any optimal blowup repair B. Every induced transversal is a Ferrers matrix on the original labels. Its mean error is D(B,A⊗J_k)/k² and each error is ≥D(A). Equality follows, and every transversal is itself optimal (all choices have positive probability). Rank cannot increase on deletion of rows or columns, and lifting a minimum-rank optimal repair has the same rank, proving the second assertion.

For the final bound, compare four transversals differing only at one row clone and one column clone. Their errors are equal, so the alternating difference of the four corresponding bits of B vanishes (the error sign within a block is fixed by A). Each block therefore has zero mixed differences. A binary such block is either constant, row-dependent only, or column-dependent only: a differing pair of rows must differ by a constant ±1 everywhere, forcing those rows constant, hence every row constant; if rows do not differ, the block depends only on columns.

Let R be the number of nonconstant row-dependent blocks, C the number of nonconstant column-dependent blocks. They are disjoint, R+C≤mn. In a row group all B-row neighborhoods are nested. Strict successive changes consume disjoint row-dependent blocks, and each consumes ≥2: flipping a block changes the transversal error by ±1, the total is unchanged. Thus the number of distinct row vectors is at most m+floor(R/2); analogously columns ≤n+floor(C/2). Rank of a Ferrers matrix over every field is exactly the number of distinct nonzero nested row vectors: take their successive differences on disjoint nonempty supports. Hence rank ≤ min(m+R/2,n+C/2)≤(m+n)/2+mn/4. In particular an arbitrarily refined 8×8 board has every nearest repair of rank≤24. The bound is not asserted sharp. No cryptographic application is invoked.

## Complete exact nearest-repair histograms for the three extremal 8×8 types
Use fixed named row and column labels. For an order p of the rows, each original column yields optimal prefix lengths K_j (where its signed prefix sum is maximal). Keep only orders with summed cost20. The contribution of the order to the *distinct matrix* count is obtained by choosing one prefix length in each K_j, requiring that every descent p_i>p_(i+1) be used as some column cutoff at i+1. Indeed identical adjacent output rows are precisely those with no cutoff there, and require increasing original labels to give one canonical order, the unique decreasing-inclusion order with ascending ties. Thus each labeled matrix is counted once. Its rank on all fields is number of distinct positive chosen cutoff lengths. Subset DP over 9 bits tracks the used cutoffs exactly.

- Input rank 4, rows 240,204,170,150,105,85,51,15: 9216 optimal row orders, 134016 order-dependent choices before deduplication; 73536 distinct nearest matrices. Rank histogram at ranks0..8: 0,0,0,0,0,2016,23520,38784,9216. All-order cost histogram {"20":9216,"21":14208,"22":10752,"23":5376,"24":384,"25":384}.
- Input rank 5, rows 240,204,170,150,105,85,27,39: 7808 optimal row orders, 88416 order-dependent choices before deduplication; 49232 distinct nearest matrices. Rank histogram at ranks0..8: 0,0,0,0,0,1272,15288,26016,6656. All-order cost histogram {"20":7808,"21":15232,"22":12800,"23":3456,"24":1024}.
- Input rank 6, rows 240,204,170,86,105,149,27,39: 6464 optimal row orders, 62464 order-dependent choices before deduplication; 33504 distinct nearest matrices. Rank histogram at ranks0..8: 0,0,0,16,80,960,10752,17536,4160. All-order cost histogram {"20":6464,"21":16384,"22":13696,"23":3584,"24":192}.
The minimum possible rank of an optimal repair is respectively 5,5,3, not monotone in the original ranks. By the preceding rounding theorem those three minima survive every uniform refinement. Thus input rank alone neither determines tariff nor rank of the best repair.

### Replay (Python 3)
```python
from itertools import permutations
from collections import Counter
for A in ([240,204,170,150,105,85,51,15],
          [240,204,170,150,105,85,27,39],
          [240,204,170,86,105,149,27,39]):
    H=Counter(); costs=Counter(); opt=0; allways=0
    for P in permutations(range(8)):
        ks=[]; total=0
        for j in range(8):
            w=[(A[i]>>j)&1 for i in P]
            s=[0]
            for b in w: s.append(s[-1]+2*b-1)
            M=max(s); total+=sum(w)-M
            ks.append([i for i,v in enumerate(s) if v==M])
        costs[total]+=1
        if total!=20: continue
        opt+=1
        descent=sum(1<<i for i in range(1,8) if P[i-1]>P[i])
        dp=Counter({0:1})
        for k in ks:
            nd=Counter()
            for mask,c in dp.items():
                for t in k: nd[mask|(1<<t)]+=c
            dp=nd
        allways+=sum(dp.values())
        for mask,c in dp.items():
            if mask&descent==descent: H[(mask>>1).bit_count()]+=c
    print(opt, allways, sum(H.values()), [H[r] for r in range(9)], sorted(costs.items()))
```

## Cross-links
* [Ferrers contact tie packing](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/ferrers-contact-tie-packing-and-outer-syndrome.md): canonical cutoff DP retains the ties instead of dropping them.
* [Ferrers prescribed-hole repair](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/ferrers-prescribed-hole-repair-and-nested-comparison-fibers.md): the same nested comparison criterion controls the rank and transversal rounding.
* [Catalan flexible widths](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/catalan-rounding-flexible-widths-and-signed-blocks.md): conservation of the rounding budget makes a local variation pay in pairs.
* [Peer shared-fiber equality](https://github.com/eliottcassidy2000/math/blob/main/research/hadamard-common-fiber-helly-equality-weighted-hypertree-census-20261223.md): actual named overlapping cells, rather than averaged scalar, govern equality. Here every transversal must achieve equality; that forces stripe blocks.
