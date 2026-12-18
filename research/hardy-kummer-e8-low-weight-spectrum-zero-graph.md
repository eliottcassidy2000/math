# The low-weight spectrum of the 28-read E8 bank is an eight-vertex graph census

The [previous all-depth result](https://github.com/eliottcassidy2000/math/blob/fbd1a022ab59826096899fdb9231bf707e16e240/research/gilbreath-e8-unedited-marked-distance-all-depths.md) found the weight-12 pure-nuisance directions of the unedited bank. The same coefficients give an exact answer through weight 16, without a search at each precision. Write m=2^s. The counts below are counts of labeled input differences, not ordered transcripts:
```
weight      m=2          m≥4
  0          1            1
 1..11       0            0
 12         28           21m−14    all pure nuisance
 13         56            7m+84    all marked
 14,15       0            0
 16         35           280m−735  exactly 35 pure nuisance
```

## Rewrite the tests as all edges of K8

The input is (x,u_1,…,u_6) modulo m, with u_7=0 and U=Σu_i. The 21 pair rows read x+u_i+u_j for i,j≤7, and the seven omitted-singleton rows read U−u_i. Work modulo 2m and use vertex labels
```
v_i=2u_i+x  (i≤7),        v_8=−2U−x.
```
The pairs with vertex 8 give −2(U−u_i); other pairs give twice their read. Therefore an edge vanishes exactly when v_i+v_j=0 mod 2m. The labels have the same parity and satisfy Σ v_i=6v_7. Conversely every such tuple comes from its v_7 lift of x and the indicated u_i; each input has exactly two lifts differing by a common addition of m. A mark is nonzero exactly when v_7 is not self-opposite.

The zero graph is a union of cliques at the two self-opposite labels 0,m and complete bipartite graphs on populations at an opposite nonself pair ±t. Empty shores give isolates. On eight vertices, enumerating constituent sizes is enough: a zero graph with ≥17 edges needs a self-opposite clique of size ≥7. The relation Σv_i=6v_7 then forces all eight labels equal (if v_7 is the outsider it satisfies 5v_7=7c, with c self-opposite). This is just the zero input.

## Weights 12 and 13

For 16 vanishing edges the types are K_(4,4) or K_6 plus an edge. K_(4,4) has total label sum zero, so 6v_7=0 would force its mark self-opposite, impossible in that component. For K_6 plus an edge choose the six-clique label c in {0,m}. If v_7=c, the two outsiders have opposite even labels and neither equals c. Choose their two named positions in binom(7,2)=21 ways, and an ordered label for a fixed one of the two positions in m−1 ways. If v_7 is outside, the two outsiders must both take the other self-opposite label, and there are seven ways to choose its partner. The factor two for c cancels the factor two for the lifts. This gives 21(m−1)+7, all pure nuisance.

For 15 vanishing edges, the types are K_6 and two nonadjacent outsiders, or K_(3,5). In the clique case the mark cannot be in the clique, because the outsiders would have opposite labels by Σv_i=6v_7. If v_7=x' is outside, the other label is 5x'; both are even, x' is not self-opposite, and the pair cannot be opposite since 6x'≠0. This gives 7(m−2) difference vectors. In K_(3,5), take t=v_7. If the mark is in the small shore, −2t=6t forces 8t=0, and there are 21 choices for its two partners. If the mark is in the large shore, 2t=6t forces 4t=0, and there are 35 choices. In both counts exclude the two self-opposite t values and divide by two for the lifts. The added count is 56 at m=2 and 98 at m≥4.

## Weights 14 to 16

Fourteen zero edges cannot occur in the component size list. Thirteen zero edges only occur for two self-opposite cliques of sizes 5 and 3; their total label sum is m, whereas 6v_7=0. So weights 14 and 15 are absent.

Twelve zero edges allow K_4+K_4, K_5+K_(1,2), K_(2,6), or K_(3,4) plus an isolate. The first type gives binom(8,4)/2=35 pure nuisance cases. For K_5+K_(1,2), use c for the clique's label and t for the singleton shore's label; the sum is c−t. Wherever the mark lies, the relation forces t=c (or t a unit multiple of c, hence c), so the type is impossible. K_(2,6) likewise forces the nonself mark to be self-opposite: depending on its shore 10t=0 or 2t=0.

For K_(3,4) plus an isolate, use t on the 3-shore, −t on the 4-shore, and y on the isolate; the sum is −t+y. Applying Σv_i=6v_7 gives:
- Mark in the 3-shore: y=7t, requiring 8t≠0 for a nonself t and an isolate not joined to the component. There are 7 binom(6,2)=105 assignments of the three labeled parts.
- Mark in the 4-shore: y=−5t, requiring 4t≠0. There are 7 binom(6,3)=140 assignments.
- Mark on the isolate: t=−5y, requiring 4y≠0. There are binom(7,3)=35 assignments.

The other possible exclusion in each of these checks is 6t=0 or 6y=0, already forbidden by nonselfness. Every allowed parameter yields a common parity automatically. Thus this type adds
```
[105(2m−gcd(8,2m)) + 175(2m−gcd(4,2m))]/2.
```
These are all marked. Adding 35 gives the stated counts. This uses the full gap between opposites, not just the binary code: the forbidden graph types are removed by the one integer relation that remembers the mark.

Direct enumeration of every input at m=2,4,8 gave (weight 12,13,14,15,16) respectively (28,56,0,0,35), (70,112,0,0,385), and (154,140,0,0,1505), agreeing with the classification. The graph of zero reads is an exact complete-graph incidence transfer, not an equivalence with arbitrary tournament orientations or a prime-gap result.
