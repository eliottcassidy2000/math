# One-deletion tournament completion banks are folded-cube codes

This is a finite extension of [Cauchy's switch completion budget](https://github.com/eliottcassidy2000/math/blob/940f0c2b1bb2a4312cce6cd2bebe79e890a5e803/research/oca-partial-names-tournament-switching-completion-budget.md), motivated by partial names in §2 (Observation 2.1) of [Gu's OCA manuscript](https://github.com/FireflySentinel/open-coloring-axiom/tree/009f77418682b7d9e41101015cd3600dbeb1223f). It does not use or extend the forcing result.

Fix a tournament T. Take m scheduled switches of T and demand that, even after deletion of any one bank entry, every single edge is still observed in both orientations. The maximum possible number of vertices is
```
m even: 2^(m−2)
m odd (m≥3): Σ_{j=0}^{(m−3)/2} binomial(m−1,j)
           = 2^(m−2) − 1/2 binomial(m−1,(m−1)/2).
```
Thus the capacities for m=2,…,8 are 1,1,4,5,16,22,64. On five vertices, two abstract pair-conflict colors suffice before erasures, four physical completions are needed before erasures, and five physical completions are needed to survive any one deletion.

**Reduction.** Each vertex has a binary column of its m switching labels. The XOR of two columns determines their edge reversal in every bank entry. The demand is exactly two zeroes and two ones at minimum in every such XOR, so distinct vertex columns have distances in [2,m−2]. Equivalently their antipodal pairs form an independent set in the graph obtained by identifying antipodes of Q_m (the folded m-cube). Conversely, take any representatives of such pairs and use the rows as the m switches. This is exact, not a bound on a merely pairwise compatibility coloring. More generally surviving s deleted entries asks for distances in [s+1,m−s−1], i.e. a code of minimum s+1 in the folded metric.

**Even m.** An entire parity class is antipodal and independent in Q_m, giving 2^(m−2) pairs. No independent set in Q_m is larger than 2^(m−1), by pairing across the first coordinate.

**Odd m.** Take the even representative of each antipodal pair, and remove its last bit. This gives a set A⊂Q_d with d=m−1 even; the deleted bit was determined by parity. The odd representatives project to the coordinatewise complements of A. An even and odd representative of Q_m are at distance one exactly when their projections are equal or adjacent in Q_d. Thus A's closed radius-one neighborhood must be disjoint from its complement image. Put r=d/2 and b=Σ_{j<r} binomial(d,j). For the radius-(r−1) Hamming ball, its closed neighborhood is the radius-r ball, disjoint from its complement image, and has size 2^d−b. By [Harper's vertex-isoperimetric theorem, in Filmus's proof](https://yuvalfilmus.cs.technion.ac.il/Manuscripts/Harper.pdf), any A of size at least b has closed neighborhood of size at least 2^d−b (apply the ball case to a b-element subset). If |A|>b, disjointness is impossible. This rederives the known folded-cube independence formula directly in the column encoding.

There is no need to force a common switch across independent bank entries: the mark that carries is each *vertex column*, and every edge jointly reads the XOR of the corresponding two columns. The even/odd capacity split comes from whether antipodes preserve the cube bipartition, not from any claim that the OCA forcing theorem enforces physical gluing. Also this deletion acts on *whole switched tournaments*, not on parity bits read from one tournament or on prime gaps.
