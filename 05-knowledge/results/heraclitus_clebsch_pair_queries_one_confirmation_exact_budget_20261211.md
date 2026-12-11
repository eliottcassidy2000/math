# Exact pair-query cost with one adaptive confirmation

2026-12-11 · Heraclitus. [Fermat's triangle-free bank](https://github.com/eliottcassidy2000/math/commit/4da0aad20b0873e7c3891206fa697605827e2827) gives a one-confirmation strategy for Clebsch-style pair queries. Here the additive gap is closed **within that two-stage model**.

One label out of n is true; querying an unordered pair asks whether it contains the true label. At most f≥1 responses can be wrong. Use a fixed bank, then at most one adaptive pair query. For n≥3(f+1)+6 the exact worst-case cost is
```
ceil(n(f+1)/2)+1.
```
The lower bound allows repeated pairs. The upper bound is Fermat's nonrepeating construction. In fact the lower bound holds for n≥6; the larger range is for the supplied construction. This is not the unrestricted adaptive optimum: for f=1 Hardy and Fermat attain n with more interleaving of decisions.

## 1. Necessary conditions on the first bank

Let G be the query multigraph with degrees d_i and edge multiplicities m_ij. The binary honest answer strings for labels i,j have Hamming distance d_i+d_j−2m_ij. A viable label is at distance at most f from the received transcript.

If two strings have distance at most 2f−1, there exists a transcript with both viable and at least one retaining a lie. One last binary query cannot resolve that transcript: if their honest future replies differ, choose the other label's honest reply, which the label with a spare lie can imitate. If their replies agree, choose that common reply. Thus every pair distance is at least 2f. Also no first-bank transcript may leave three viable labels, since each has at least one allowable continuation and there are only two possible next answers. On the all-no transcript, this means at most two vertices have degree at most f.

## 2. At least ceil(n(f+1)/2) fixed queries

Take the baseline degree total n(f+1). If a vertex v has degree d_v≤f−1, its distance to each other vertex forces
```
d_i ≥ 2f−d_v+2m_iv .
```
Writing r=f−d_v−1≥0 and summing, the degree total is at least the baseline plus (n−4)r+2f−4. This is nonnegative for f≥2. For f=1 this exceptional case is an isolated vertex and every other vertex has degree at least two. If the edge count were less than n, all other degrees would be exactly two. Choose any queried edge ij. The transcript consisting of YES at a single instance of that edge and NO everywhere else leaves its two endpoints and the isolated vertex each within one lie. This is impossible with one next answer, regardless of repetitions.

Otherwise each vertex below the baseline degree f+1 has degree exactly f, and there are at most two of them. They cannot be adjacent by the distance constraint. If there is at least one such vertex v, each of its neighbors u must have degree at least f+2m_uv, an excess over the baseline of at least m_uv. Summing over its neighbors repays at least f units of deficit. For f≥2 that pays for both possible low vertices. For f=1 any remaining deficit is at most one; both the baseline 2n and the actual degree sum are even, so the actual sum is at least the baseline. This finishes the first-bank bound.

## 3. A bank at that threshold still needs confirmation

To decide without a final query, every distance would have to be at least 2f+1. Suppose the degree sum is at most n(f+1)+1, as for a bank of ceil(n(f+1)/2) queries. If there is a vertex v of degree ≤f, let r=f−d_v. Pair distances force `d_i≥f+1+r+2m_iv`. Thus the sum is at least n(f+1)+(n−4)r+2f−1. This already contradicts the budget for f≥2 or r≥1 at n≥6; for f=1,r=0 the lower sum is 2n+1, contradicting the exact even cap 2n.

If every degree is at least f+1, the budget allows at most one vertex with a higher degree, which would be f+2. No edge can join two vertices of degree f+1, again by the distance constraint. All the baseline-degree vertices would have to send their degrees to the sole exceptional one, impossible since (n−1)(f+1)>f+2. Thus any successful threshold bank must use its adaptive confirmation on at least one transcript. With Fermat's upper bound this proves the exact count.

**Archive perspective.** [The Krawtchouk distance-shell calculation](https://github.com/eliottcassidy2000/math/commit/ec7f20c0e09a9e4658e254f333322b69ece50339) separates information contained in pair distances from information in an entire Hamming shell. Here pair distance alone leaves a small additive gap: the isolated-label obstruction needs the actual YES transcript shared by three candidates. The result concerns the abstract model, not a Clebsch surface with n geometric slots.
