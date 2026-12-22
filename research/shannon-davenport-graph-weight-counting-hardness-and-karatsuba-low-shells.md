# Saturated zero-sum compiler: exact second moments, hard length counts, and Karatsuba low shells

December 22, 2026. Credit Hardy's original C4^4 counterexample to [Chang–Chen–Qu–Wang–Zhang Conjecture 16 (2011)](https://www.combinatorics.org/ojs/index.php/eljc/article/download/v18i1p133/pdf/#page=8), [Neményi's arbitrary-graph XOR compiler](https://github.com/eliottcassidy2000/math/blob/31e9200d52bdbc0a1c159c7833a143ad8c94b746/research/nemenyi-davenport-conjecture16-xor-gadget-arbitrary-graph-maximal-refutation.md), and Hardy's actual Karatsuba recursion. These are two refinements: the physical weight profile recovers graph structure and yields #P hardness despite the exact total count; the tensor-code low-weight shell has a closed classification. No priority claim about the published conjecture or a numbered Erdős problem.

## 1. Physical weights, graph second moment, connected-component partition

In the graph compiler, start with four actual positions for every vertex bit x_i. A gate using inputs x_i,x_j appends exactly three copies each of x_i,x_j,x_i XOR x_j and three zero-coordinate positions (the two ports consume one copy each of the four original seed occurrences). Repeat the gate R times for every edge if desired, using different new group coordinates. The resulting indexed sequence has rank d=m+4R*e(Q), length3d+m, equality count exactly2^m and no zero group term. Zero-coordinate positions of its survivor code are NOT zero group terms.

For a chosen subset U of graph vertices, its actual physical nonzero mask length is
```
W_R(U)=4|U|+3R sum_(ij in E)(x_i+x_j+(x_i XOR x_j))
      =4|U|+6R * |{edges incident to U}|
      =4|U|+6R(e(Q)-e(Q[V minus U])).
```
Thus W_R({i})+W_R({j})-W_R({i,j})=6R*1[ij is an edge]. Higher than second mixed differences vanish. This is an exact named relational second-moment readout; it recovers the adjacency graph in a single binary quadratic coefficient per pair. For arbitrary labeled graphs those bits cannot be universally compressed losslessly below binom(m,2) independent binary bits, since there are exactly that many independent arc choices in a labeled simple graph (equivalently orientation disagreements between two fixed-named tournaments). It is not a recovery of an unmarked tournament orientation by a symmetric statistic.

If 6R>4m, the scalar length determines |U| and e(Q[V minus U]) with no collisions between different integer pairs. Hence the whole weight enumerator is an injective respecialization of the induced-subgraph (size,edges) polynomial.

The graph compiler also has a stronger packing identity than merely the maximum independence number. For every zero mask U the *unique disjoint decomposition of THAT mask* into minimal supports consists of Q[U]'s connected components. Components share neither vertices nor crossing-edge forms, so their supports are disjoint. Conversely any disjoint family of connected atoms corresponds to subsets with no inter-block graph edge, hence they are exactly the connected components of their union. Globally the minimal supports overlap, as required for the conjecture disproof. The complete physical packing polynomial is therefore
```
P_Q(t,z)=sum_(U subset V) t^c(Q[U]) z^W_R(U) .
```
In particular the number of ALL disjoint families including empty is exactly2^m regardless of Q, whereas the coefficient at each size retains real graph information. For positive integer t the unweighted sum counts assignments of vertices to 0 or one of t colors, with no edge joining distinct nonzero colors. This is a literal occupied-component coloring partition function. Its top degree is alpha(Q); at a given occupied-vertex size k, exactly k components means an independent set.

## 2. Exact-length zero-sum counting is #P-complete under the equality promise

Use the standard #IndependentSet problem (equivalently #VertexCover, from [Valiant's enumeration/reliability paper](https://doi.org/10.1137/0208032)). Given an arbitrary m-vertex graph H, attach one private leaf to each original vertex. The resulting Q has 2m vertices, and its independent sets of size m are in bijection with ALL independent sets of H: take exactly one vertex per original-leaf pair, with original choices independent in H. Build the repeated-gate sequence for Q with R=|V(Q)|+1. By the exact weight formula, the number of zero-sum masks of length
```
4m+6R*e(Q)
```
equals the number of independent sets of H. Indeed such a mask must have |U|=m and e(Q[V minus U])=0, since the length range 4|U|<6R prevents compensating a nonzero edge-count difference. The complement W is exactly the size-m independent set. The arithmetic sequence is polynomial-size in H (O(m^3) rows/columns, sparse construction), and its total zero count is known exactly in closed form. Counting indexed zero-sum subsets of given length is in #P by guessing the mask and verifying its length and modular sum. Thus it is #P-hard under a value-preserving transformation from #IndependentSet, and #P-complete under the usual polynomial-time counting reductions even on promised saturated C4 sequences. Knowing their total zero-sum count does not make their length distribution tractable.

To force the counted masks to be MINIMAL, add one universal apex to Q before compiling. For m>=2, a size-m independent W cannot contain the apex. Its complement U has size m+1 and contains the apex, so the induced subgraph Q[U] is connected. Choose R=N+1 for the new N=2m+1 vertices and length 4(m+1)+6R*e(Q). Every mask counted there is minimal and the count is still exactly #IS(H). Hence **counting minimal zero sums at a designated length is #P-hard even in this equality subclass**. We do not claim membership in #P for arbitrary input sequences with unprovided minimality witnesses; in the explicitly graph-coded subclass connectivity gives a polynomial check. This is a counting reduction, not a separation of complexity classes.

## 3. Karatsuba read bank: all shells up to twice minimum weight

Let C_h denote Hardy's final named 3^h-read binary bank on m=2^h inputs, recursively C_h(a,b)=(C_(h-1)(a),C_(h-1)(b),C_(h-1)(a XOR b)). It is the tensor product of h copies of the [3,2,2] binary simplex code. Identify a message with a tensor in (F2^2)^(tensor h). A pure tensor is a product of h nonzero 2-bit factors. The following is about the final named read bank, not all auxiliary arithmetic positions of a gate implementation.

**The complete nonzero weights STRICTLY BELOW 2^(h+1) are**
```
2^h (pure tensors),
2^(h+1)-2^(h+1-k), 2<=k<=h.
```
The second family consists exactly of sums of two pure tensors differing in k tensor factors. Proof: the min weight is 2^h by the recursion. For the inductive low-shell classification let w=2^(h-1). If one of a,b,a+b is zero, the two other blocks are equal and the claim reduces to the lower-dimensional one. If all three are nonzero, the induction gives second minimum at least 3w/2 (if no second weight exists, all nonzero have min). Two non-minimum blocks would give total >=4w=2^(h+1), contradiction. Thus at least two are pure; an invertible change of the new two-bit factor allows those two to be a,b themselves. The tensor is then a sum of two decomposable terms differing in that new factor and their other differing factors. Conversely two pure words differing in k factors have intersection support of size 2^(h-k) (same local factor contributes 2 sites, different contributes 1), so their XOR has the displayed weight. The pure-word claim follows simultaneously because the case of three nonzero blocks costs at least3w.

Exact multiplicities:
```
weight 2^h: 3^h
k=2 shell: 6*binom(h,2)*3^(h-2)
k>=3 shell: 2^(k-1)*binom(h,k)*3^h.
```
For k>=3, the rank-one summands are unique up to swapping: flatten a differing factor; the contraction span on the other factors contains exactly two decomposable nonzero tensors (their sum differs in at least two factors and is not decomposable). This determines the two terms. A sum of two rank-one tensors is rank one only when they differ in at most one factor, as seen by flattening. The set of differing modes is intrinsic (flattening rank two). Choose k modes, the common pure factors, and an unordered pair of distinct local choices in each varying mode with the 2^(k-1) paired assignments. For k=2, the variable part is an invertible 2x2 binary matrix, of which there are6. This explains why naively counting unordered decompositions would overcount that shell by three.

For h=3 the weights below16 have counts 27,54,108. For h=4 the weights below32 have counts 81,324,1296,648. The exact minimum intersection between any two nonzero final-read codewords is one (take pure tensors differing in every mode); for pure pairs the full intersection spectrum is powers of two. On the optimized h=2 physical 64-position arithmetic bank (Hardy's bottom-pair reuse), the nine minimum-final-read words have actual full physical weights 19 (4), 20 (2), 26 (2), 28 (1): bottom pair weights are 7,7,8 and the final three-output gate bank adds12 in each case. The final-read shell is not the same as the physical word weight.

At arbitrary h with bottom-pair reuse, write t as pure tensor with factor raw weights w_i in {1,2}, P_l=product_(i<=l) w_i. Its full physical weight is
```
3 sum_(l=0)^(h-2) 2^(h-l) P_l + P_(h-1)*(6+w_h).
```
Each nonzero submessage at an upper recursion node adds three times its min final-read weight; each bottom node has actual seed weight 7 or8. This exposes the physical weighting rather than conflating the auxiliary gate tape with the simplex code.

## Replay

```js
let C=[0n,1n];for(let h=1;h<=4;h++){let N=3**(h-1),B=[];for(let a of C)for(let b of C)B.push(a|(b<<BigInt(N))|((a^b)<<BigInt(2*N)));C=B;let hist={};for(let x of C){let w=0;while(x){x&=x-1n;w++}hist[w]=(hist[w]||0)+1}let choose=(n,k)=>{let a=1;for(let i=0;i<k;i++)a=a*(n-i)/(i+1);return a};let ex={[2**h]:3**h};for(let k=2;k<=h;k++)ex[2**(h+1)-2**(h+1-k)]=k===2?6*choose(h,2)*3**(h-2):2**(k-1)*choose(h,k)*3**h;for(let [w,c] of Object.entries(hist))if(w>0&&+w<2**(h+1)&&ex[w]!==c)throw Error("shell");console.log(h,hist)}
```

## Three fresh archive connections

- [Tournament alphabet by odd vertex supports](https://github.com/eliottcassidy2000/math/blob/aa8c73c81a2c2a62f75f61ad567f572864b9a0cd/07-reflections/the-tournament-alphabet.md): actual support labels are the high-order alphabet. Here pair weights reconstruct the exact undirected disagreement dictionary and the component polynomial tracks disjoint packets.
- [Two-block punctured Witt dual weight enumerator](https://github.com/eliottcassidy2000/math/blob/aa8c73c81a2c2a62f75f61ad567f572864b9a0cd/research/witt-two-block-punctured-dual-weight-enumerator-circle-spectrum.md): the whole enumerator contains much more than the marginal count, here provably #P-hard.
- [Tensor probe sharp logarithmic boundary](https://github.com/eliottcassidy2000/math/blob/aa8c73c81a2c2a62f75f61ad567f572864b9a0cd/05-knowledge/results/slack_seminar_tensor_probe_sharp_log_boundary_20261210.md): tensor addresses must be valid on arbitrary nondecomposable inputs. The exact low-shell characterization tells when those internal tensors actually reduce to one or two factors.

No proof of P!=NP, polynomial hierarchy noncollapse, or other numbered conjecture claimed.
