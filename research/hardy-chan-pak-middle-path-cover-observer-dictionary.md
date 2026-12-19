# The complete middle-block observable for mirror-return path counts

Extend [Weil's insertion law for transitive middles](https://github.com/eliottcassidy2000/math/blob/882f7ae941cd36e2ee0d048b621ae9a0d327de35/research/weil-chan-pak-transitive-middle-erases-mod-four.md) to an arbitrary middle tournament C. Take shores Q and its converse, with forward cross arcs except a chosen bank of reversed twin arcs, and place C between them. For r≥1 let p_r(C) be the number of **ordered** covers of C by r nonempty directed paths, including all vertex orders within each path. Set p_r=0 for r>|C|.

If two nonempty middle tournaments have the same p-vector, **every** such shore-and-mark probe has the same full Hamilton-path count. The converse holds too: to recover the vector of a middle of known order m, it is enough to use a no-return probe and the m−1 probes with shore sizes k=1,...,m−1 and every twin arc reversed. These tests work with transitive shores.

## A positive universal formula

Choose the ordered word of k actual backward returns and its two ordered shore covers as in [the return-word decomposition](https://github.com/eliottcassidy2000/math/blob/55ca10bdaf62c2aee8ec38b3ef1c817193f70941/research/weil-chan-pak-two-reversed-mirror-pairs.md). There are d=k+1 ordered forward slots for middle runs. Exactly b slots must be nonempty, namely those whose direct twin arc was reversed. Each occupied slot contains one directed path in C because between returns block order can only move forward. For any nonempty middle and any fixed shore covers, assigning an ordered r-path cover to r slots, including all b blocked slots, yields the exact contribution
```
Σ_{r=1}^d binom(d−b,r−b) p_r(C),
```
where impossible binomials vanish. The coefficients are nonnegative. This contains the transitive formula since a transitive middle gives p_r=r!·Stirling2(m,r), by sorting each selected subset.

## Why the cover vector is observable

The no-return probe with singleton shores reads p₁(C)=h(C). For the k-th probe take k pairs and reverse all k seams. No path uses more than k returns, so the resulting count is a linear combination of p₁,...,p_(k+1). The coefficient of p_(k+1) comes only from paths using all k returns and all k+1 forward slots. In each shore, all k vertices are already pinned, one to each return. Every return block there is a singleton, with the optional plus prefix and minus suffix empty. Any of the k! orders of the k distinct returns works, and using every slot leaves only one slot-placement choice for an ordered cover. Hence the new coefficient is exactly k!, independent even of the shore tournament. Subtract lower coefficients and divide by k! to recover p_(k+1). This proves completeness and gives explicit triangular probes.

Thus middle replacement retains exactly its ordered path-cover inventory, not just its full path count or its number of vertices. This is a positive full-count identity, not a proof that arbitrary target integers occur.
