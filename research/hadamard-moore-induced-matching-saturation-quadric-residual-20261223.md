# Saturating the Moore induced-matching bound leaves a generalized quadrangle (pass 155)

Directory 000094: operational technology excluded. Independent continuation of [physical raw read bounds](https://github.com/eliottcassidy2000/math/commit/cf68a7d9f455edeee8e1819fc1e0bbb48d45ae6e). The cut-phase last-block graph is induced matching; its spectral bound on Moore graph degree d is |M|<=v(1−lambda_min)/(2(d−lambda_min)). We classify its equality geometry and exhibit exact HS saturation.

Write d=q²−q+1, eigenvalues d,q−1,−q; q=2,3,8 for d=3,7,57. If induced matching endpoint set S attains bound then

    s=|S|=(q+1)v/(d+q)=q³−q²+2,
    outside size n=q(q−1)(q²−2q+2).

Equality in spectral mixing for 1_S implies its orthogonal component entirely in −q eigenspace. Thus every outside vertex has exactly q+1 neighbors in S, and every S vertex has one neighbor in S and d−1 outside. The complementary graph T is regular of degree k=d−q−1=q(q−2).

Let M be matching involution adjacency on S, B incidence S-to-T, C adjacency on T. Moore identity in blocks gives

    BB^T=(d−2)I+J−M,
    B C=J−(I+M)B,
    C²+B^T B=(d−1)I−C+J.

Consequently the outside blocks are a group-divisible design: s/2 mate pairs, block size q+1, each point replication d−1; any two points not in the same mating pair share exactly one outside block, mates share zero. This is substantially more specific than the raw-read upper bound.

For d>=7, BB^T is positive definite; on mate-antisymmetric subspace eigenvalue d−1, on mate-symmetric zero-sum d−3, on constants (d−1)(q+1). B^T embeds these into outside eigenvalues 0 (s/2), −2 (s/2−1), k (1), respectively. Orthogonal complement ker B has just eigenvalues q−1 and−q by last Moore relation, multiplicities fixed by dimension and trace.

## Literal HS generalized quadrangle
At d7 q3, bound 10 matching edges. Saturated S size20, T size30 and cubic. Spectrum T is 3^1,2^9,0^10,−2^9,−3^1. Thus T connected (simple top eigen) and bipartite (−3 eigen). No 4cycles by original girth. Trace T^6=2610 equals tree closed-walk count 30*3*(5*3²−6*3+2), so no 6cycles. Therefore girth >=8. From any point of this cubic bipartite graph, its 3 neighboring line vertices and 12 line vertices at distance3 are distinct, covering all15 lines. Every nonincident point and line have unique path length3. This is exactly a generalized quadrangle of order(2,2) as an incidence graph, not a superficial numerical echo.

Exact existence certificate in HS realization: vertices P(i,j),Q(i,j), i,j mod5. Within P fixed i steps ±1; within Q fixed i steps ±2; cross P(i,j) to Q(k,ik+j) for every k. The following ten pairs form an induced matching (20 endpoints):
```
Q42 Q44
Q32 Q34
Q21 Q23
Q11 Q14
Q01 Q03
P44 Q22
P34 Q33
P20 Q43
P12 Q02
P00 Q10
```
Direct adjacency check among all 190 endpoint pairs gives exactly these ten edges, and every other vertex has 4 neighbors in S. A deterministic greedy-color clique search on the induced-matching compatibility graph found this after 33 search nodes; explicit list certifies it without trusting the search. Thus HS cut-phase physical last-block size10 is exact and its residual is a genuine GQ, explaining the special degree7 transition in another language.

For hypothetical57, matching bound225, saturation requires S450, T2800 regular48; group divisible design type2^225 block9, replication56. Spectrum T predicted 48^1, 7^1280, 0^225, −2^224, −8^1070. This is a necessary equality structure only; existence of graph or saturated matching is not established.

## Atlas roots
- [Cubic pinch ribbon matching Gram](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/cubic-pinch-ribbon-matching-gram-holonomy-and-girth.md): actual matching shape controls closing cycles.
- [Physical Catalan price spectrum](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/catalan-four-center-cap-two-exact-price-spectrum.md): exceptional vertex count forces exact geometry.
- [CRT bucket pure interactions](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/crt-bucket-merger-parity-and-pure-interactions.md): paired groups versus pooled counts.
The result links our physical query budget to the Moore-to-generalized-quadrangle transition, and gives an explicit residual geometry for attempting sharper degree57 bounds. It does not settle Moore graph existence.
