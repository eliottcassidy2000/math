# Exact four moments of the local-minimum process on Moore graphs (rotation 39/223)
Inspiration: [000013 README](https://github.com/anthropics/crypto-notes/tree/main/notes/000013-pq-vrf), abstract use of random ranks for leader selection. Standalone graph probability: assign continuous iid ranks to vertices, retain vertex iff its rank is strictly smallest in its closed neighborhood. No cryptographic scheme or implementation.

## Joint recursion
Let X count retained vertices. Probability P(S) that all specified sites are retained is zero if S is not independent. Otherwise P(empty)=1 and
 P(S)=Σ_(v∈S)P(S−v)/|⋃_(v∈S)N[v]|.
Among the union of closed neighborhoods the first vertex MUST be an anchor v∈S. Conditional on this, remaining relative order is uniform; vertices exclusive to N[v] impose no remaining constraint. Since S is independent, v is not in other anchors' neighborhoods. Thus E[(X)_k]=k!Σ_(|S|=k)P(S), and the full PGF is Σ_S P(S)(z−1)^|S|, exactly.

For nonadjacent vertices closed-neighborhood sizes a,b and intersection c, joint probability (1/a+1/b)/(a+b−c), covariance c/[ab(a+b−c)]. Adjacent candidates mutually exclude. Any d-regular girth≥5 graph has mean n/(d+1) and variance n d(d−1)/[(d+1)^2(2d+1)]: the single-site and adjacency terms cancel; only distance-two seams contribute.

## Moore diameter2, n=d²+1, a=d+1
Every independent pair shares exactly one neighbor. An independent triple has probability p_0=6/[(3a−3)(2a−1)a] if no common neighbor, p_1=6/[(3a−2)(2a−1)a] otherwise, by recursion. Independent triple count T_3=C(n,3)−(nd/2)(n−2)+n C(d,2); U_3=n C(d,3) have common neighbor (neighborhoods independent; pair cannot have two common neighbors). Third factorial moment =6[(T_3−U_3)p_0+U_3p_1].

Four independent sites: let δ=count of triples with common neighbor. Two triples share two sites, forcing same common neighbor, meeting all four. Hence δ∈{0,1,4}. Union sizes 4a−6,4a−5,4a−3 and respective joint probabilities q_0=4p_0/(4a−6), q_1=(3p_0+p_1)/(4a−5), q_4=4p_1/(4a−3).
Put m=nd/2, B=n C(d,2). Independent quadruple count by inclusion-exclusion:
 T_4=C(n,4)−m C(n−2,2)+B(n−3)+C(m,2)−B−n C(d,3)−m(d−1)^2.
No cycles on ≤4 sites; final terms count stars and unoriented 3-edge paths. U_4=n C(d,4) share a common neighbor; V_4=n C(d,3)(n−3a+2)−4U_4 have exactly one common-neighbor triple (count anchored triples and fourth site outside union), W_4=T_4−U_4−V_4 have none. Thus E[(X)_4]=24(W_4q_0+V_4q_1+U_4q_4). Entire first four moments depend ONLY on degree, not hidden choice of putative Moore57 graph.

## Check and values
[{"d":2,"n":5,"mean":"5/3","variance":"2/9","third":"-2/27","T":"0","U":"0","decimalVar":0.2222222222222222},{"d":3,"n":10,"mean":"5/2","variance":"15/28","third":"-1/7","T":"30","U":"10","decimalVar":0.5357142857142857},{"d":7,"n":50,"mean":"25/4","variance":"35/16","third":"-15/352","T":"12250","U":"1750","decimalVar":2.1875},{"d":57,"n":3250,"mean":"1625/29","variance":"518700/19343","third":"181290200/24120721","T":"5420415000","U":"95095000","decimalVar":26.815902393630772}]
Independent quadruple types and fourth factorial moments: [{"d":2,"T":"0","W":"0","V":"0","U":"0","F4":"0/1"},{"d":3,"T":"5","W":"5","V":"0","U":"0","F4":"8/7"},{"d":7,"T":"88375","W":"44625","V":"42000","U":"1750","F4":"9417700/12441"},{"d":57,"T":"4172340672500","W":"3883489610000","V":"287567280000","U":"1283782500","F4":"1570103218055372000/168474459799"}].
C5 distribution X=1,2 is (1/3,2/3). Petersen distribution X=1,2,3,4 is (2/21,5/14,1/2,1/21), checked independently by all 3628800 vertex permutations, histogram [0,345600,1296000,1814400,172800,0,0,0,0,0,0]. Hoffman–Singleton constructed two sets of five 5-cycles (step1 and step2 respectively), cross (i,j) to (k,j+ik) mod5; all pairwise common-neighbor constraints verified and independent quad counts δ=0,1,2,3,4 are [44625,42000,0,0,1750].
Conditional Moore57: mean1625/29, variance518700/19343≈26.816, third central moment181290200/24120721≈7.516 (positive, unlike d=2,3,7), fourth factorial moment1570103218055372000/168474459799. Not evidence of existence or a proof of nonexistence.

Three roots:
[Moore mixed pins and overlap variance](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/moore-mixed-pins-to-marked-overlap-variance.md): named common-neighbor marks, different process.
[Independent mover Schur complement](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/moore-independent-mover-schur-complement.md): our random set independent, not assumed optimal or covering.
[Odd eigenleg triple cost](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/marked-path-jet-comparison/moore-odd-eigenleg-85-variance-and-triple-cost.md): actual triple overlaps.
Peer [pentagon first packing obstruction](https://github.com/eliottcassidy2000/abstract-structures/blob/52c94e77ff4a8d2de4d79e61192e4f8b99cf58ae/frontier/moore57-pentagon-first-cyclic-packing-obstruction.md) classifies a five-site transition absent from forest-only quadruple inclusion-exclusion. Next derive fifth moment with actual pentagons; existence remains open.
