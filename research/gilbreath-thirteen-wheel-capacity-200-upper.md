# Thirteen-wheel two-witness capacity is at most 200

The exact two-direction witness capacity for thirteen cuts is now bracketed by **166–200** in the disjoint-tile compiler. Start from the [previous exact profile screen](https://github.com/eliottcassidy2000/math/blob/59b44f39f9f1977bda13f265346e314a47549aea/research/gilbreath-thirteen-wheel-two-witness-capacity-201-upper.md). The improvement uses one extra incidence rank and distinguishes the smaller physical rows from aggregate excess weight. It does not close the capacity or prove anything about consecutive prime gaps.

## 1. Charge zero 4-sets through all triples

Consider just the low part of the family, or the complements of the high part. Let \(u\) be its number of weight-six rows and \(z\) the number of smaller rows. For a set \(T\), let \(d_T\) count weight-six rows containing it. The smaller rows' immediate lower shadows lift to at least \(5z\) distinct 4-sets \(Q\) with \(d_Q=0\), as in the prior screen. Put \(D_Q=4-d_Q\ge0\). There are 715 such \(Q\), and \(\sum D_Q=2860-15u\).

For any triple \(T\), \(\sum_{Q\supset T}D_Q=40-3d_T\ge1\) because \(d_T\le13\). If \(s_T\) of its 4-set extensions have degree zero, the same sum is at least \(4s_T\), hence at least \(1+3s_T\). Since each zero 4-set is counted at four triples,
\[
4(2860-15u)\ge286+12(5z).
\]
This yields \(u+z\le185\) on either side, removing the profiles \((13,188),(14,187),(15,186)\) at total 201.

## 2. A smaller row makes a true hole in the six-layer

Fix a smaller support \(A\) of weight \(w\). No six-row can contain a four-set \(Q\) with \(|A\setminus Q|\le1\). For a triple \(T\), its link consists of triples among the ten remaining points, with no repeated pair. If \(|A\setminus T|\le1\), this link is empty; if exactly two points of \(A\) lie outside \(T\), neither can be used by the link. The maximum on \(m=8\) or 10 points is at most \(\lfloor m\lfloor(m-1)/2\rfloor/3\rfloor\) by point degrees.

Propagate these bounds through triples, pairs and points according to \(|T\cap A|\). Writing \(b_{t,s}\) for the cap through a size-\(t\) set meeting \(A\) in \(s\),
\[
b_{t,s}=\left\lfloor
\frac{(w-s)b_{t+1,s+1}+(13-w-t+s)b_{t+1,s}}{6-t}
\right\rfloor,\quad t=2,1,0.
\]
The resulting \(b_{0,0}\) for \(w=2,3,4,5\) is \(66,131,166,179\).

The profile \((19,182)\) admits only complement-high deficit 1 or 8 (previous profile screen, with driver below). A deficit 1 leaves \(u=181>179\). For deficit 8, \(u\ge174>166\) rules out weights at most four, so there are exactly eight smaller five-rows and \(u=174\).

For each triple \(T\), let \(q\) be the number of such five-rows through \(T\). Their two-element remainders are pairwise disjoint, so the link of \(T\) can use only \(10-2q\) points. In particular \(13-d_T\ge5q-2\binom q2\) (check \(q=0,\ldots,5\)). Each five-row contains ten triples and two five-rows can share at most one triple. Thus the triple deficit is at least \(50z-2\binom z2=344\) when \(z=8\), but at \(u=174\) it is exactly \(286\cdot13-20u=238\). This excludes \((19,182)\).

## 3. Named universal coordinates close the last profile

In the last profile \((30,171)\), the low total degree is 180 and every physical coordinate occurs in either 9 or 30 low rows. Hence exactly three coordinates occur in all 30 low rows. All these rows have weight six. Their remaining triples on ten points cannot repeat a pair, which permits at most 13 rows. This contradiction excludes 201.

To replay the profile reads, take the [previous standalone code](https://github.com/eliottcassidy2000/math/blob/59b44f39f9f1977bda13f265346e314a47549aea/research/gilbreath-thirteen-wheel-two-witness-capacity-201-upper.md), replace the success return in `test` with the first line below, and use the remaining lines as the driver:

```js

return [x,y,s1,s2,P,[...DP].map(v=>[v%stride,v>>12])];
// Replace the original final driver with:
const F=frontier(201).filter(([x,y])=>x<=185&&y<=185);
if(JSON.stringify(F.map(v=>v.slice(0,2)))!=="[[19,182],[30,171]]")throw Error("profiles");
if(JSON.stringify(F[0][5])!=="[[112,1275],[112,1282]]")throw Error("weights");
if(F[1][5].some(([u])=>u!==180)||F[1][4].some(([i])=>i!==9&&i!==30))
 throw Error("universal coordinates");

```
