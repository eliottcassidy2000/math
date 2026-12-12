# A blind vertex forces its partner at a 224-edge Moore matching

In a hypothetical degree-57 Moore graph, an induced matching of 224 edges cannot have exactly one outside vertex seeing none of its endpoints. It has either zero blind vertices or **two adjacent blind vertices**. Thus all nonempty blind cases reduce to [Hadamard's edge-rooted 56×56 chart](https://github.com/eliottcassidy2000/math/commit/9013cbb25aea41133857398ce90ba119d4f6bcde), not just the cases where a second blind vertex is already found. This is a conditional structural restriction, not existence or nonexistence of the graph or of the matching.

## Signed identities and the one-sided input

Let k_v count matched endpoints seen by an outside vertex v, and let d_v=9−k_v. Write D for adjacency on the 2,802 outside vertices. The Moore equation A²=56I+J−A, partitioned at the 448 matching endpoints, gives D 1=57−k and Dk=448−2k. Thus Dd=7d+2. Counting incidence gives sum k=448·56, and counting ordered pairs of matched endpoints having an outside common neighbor gives sum k(k−1)=448·446, since exactly the partner and the endpoint itself are excluded. Consequently
     
    sum d = 130,     sum d² = 274,     sum d(d−1)=144.
     
If one blind vertex exists, use [Euler's one-sided blind-chart lemma](https://app.slack.com/archives/C0CR5PHT4LR/p1797067517451919?thread_ts=1797042152.319319&cid=C0CR5PHT4LR), which proves d>=0 throughout (its last step uses [Wegner's cage bound](https://www.sciencedirect.com/science/article/pii/0095895673900038)). This is the only one-sided input needed below.

## Support count and an odd-sum obstruction

Any outside vertex with d=0 has neighbor-deficit sum 2. It therefore cannot touch any vertex with d>=3. A vertex with d>=3 has outside degree 48+d, all of its outside neighbors positive in d, so 7d+2>=48+d. Hence the only possible symbols are 0,1,2,8,9.

The blind vertex has d=9 and spends 72 of the charge 144. There can be at most one other vertex of type 8 or 9.

- Suppose there is no other vertex of type 8 or 9. The two mass equations force 36 vertices of type 2 and 49 of type 1. The blind vertex has 57 neighbors of total deficit 65, so exactly eight neighbors are type 2 and all 49 type-one vertices are its neighbors. A type-one vertex has its entire required positive neighbor sum 9 supplied by the blind center, so it cannot touch a type-two vertex. Now take any of the eight type-two neighbors of the blind center. After removing the center, it still needs neighbor-deficit sum 7. But every other positive neighbor would have type 2, and cannot sum to an odd number.
- Suppose the other high vertex is of type 8. This leaves eight type-two vertices and 97 type-one vertices, only 105 positive vertices besides the centers. Both centers have all outside neighbors positive, of degrees 57 and 56. If adjacent, girth five separates their noncentral neighborhoods, requiring 111 positive vertices. If nonadjacent, they share at most one neighbor and require at least 112. Both exceed 105.
- Thus the other high vertex is of type 9. This uses all charge and leaves exactly 112 vertices of type 1. If the centers were nonadjacent, their neighborhoods would need at least 113 of them. Therefore the two blind vertices are adjacent.

## The exact exterior quotient

Every type-one vertex sees one blind center and cannot see any other positive defect. Every type-zero vertex sees exactly two type-one vertices, by its neighbor sum. In order (type 9, type 1, type 0), the outside equitable partition has sizes (2,112,2688) and quotient

    [ 1  56   0 ]
    [ 1   0  48 ]
    [ 0   2  46 ].

Thus every hypothetical blind chart reduces to the two-blind eigenvector and grid regime. The new obstruction to a single blind vertex is the odd residual sum at a defect-two neighbor, not a stricter scalar energy estimate.
