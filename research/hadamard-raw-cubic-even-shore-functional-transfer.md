# Even resonance with one dyadic layer: a second exact functional-graph compiler

Extends [odd-k compiler](https://github.com/eliottcassidy2000/math/commit/013e6b59c82ae828f3b37c7489a447d2cb589989) and concurrent [Kaczynski's modular metagraph](https://github.com/eliottcassidy2000/math/commit/f6001b35c48ca9428126a74f9f9bf220cf77934d). This closes the mixed case k=2d with d odd, INCLUDING 3|d (thus resonant r=6d divisible by18), where the generic metagraph has branching on both shores. The trick is that odd groups carry a constant output ratio, and their physical relay bits can be summed independently before doing the graph contraction.

Use r=3k. Group j with chirality bits z_j=(u,m,v) has no possible relays if j odd, so local ratio exactly1. If j even, let a0=u(1-b0), a2=v(1-b2), where b0,b2 are its two relay chirality bits. From the exact binomial D_j, the normalized local output ratio is
```
F_j/16 = 1 - m(a0+a2)/8 - (1-m)a0*a2/16.
```
This identity gives 1 for no active pair, 7/8 if one active pair and middle present, 15/16 if two pairs and middle absent, 3/4 if two pairs and middle present. Multiply over even j and sum all masks. Since 2^(3k)/16^(k/2)=2^k, the total distinct raw cubes is 2^k sum_{masks} product F_j.

## Eliminate the odd shore

Index the even groups by j=2t, t∈Z/d. The two physical relay indices are i0=3t, i2=3(t+d), opposite parity because d odd. Exactly one relay belongs to an even group modulo k, and the other to an odd group. All these physical relay indices are distinct. Every odd group ratio is 1, so its queried bits are independent and may be summed separately inside their even group's factor. There are k unused odd-group bits (3k/2 total minus k/2 queried), hence another factor 2^k. Let H_t(z,b) be the sum of F_(2t) over the one odd-shore relay bit, with b the retained even-shore relay. Then
```
D(6d) = 2^(4d) sum_{z_t in {0,1}³} product_t H_t(z_t,z_f(t)[port(t)]).
```
The retained even physical index i determines f(t)=(i mod k)/2 ≡3·2^(-1)t mod d and port(t)=floor(i/k). This is EXACTLY the same outdegree-one graph on odd d as in the odd-k theorem, regardless of how many incoming edges it has. Use the same two-entry tree messages and cycle traces, replacing local weight 8-H by H_t. Complexity O(d) arithmetic operations, including all d divisible by3. Input integer factors are small; the output is large.

If gcd(d,3)=1, the graph is a permutation, and after integrating the two unconstrained site bits only three 2x2 transfer matrices appear, according to whether the predecessor's queried bit is the retained endpoint, middle, or the endpoint whose relay was removed:
```
retained endpoint [[126,126],[117,126]]
middle            [[127,128],[116,124]]
removed endpoint  [[124,128],[119,124]]
```
Each entry is the explicit eight-term sum over the two unmarked site bits and odd-shore relay bit. The retained left/right position depends on t parity, but the F polynomial is symmetric under simultaneous exchange of the endpoints, so these three matrices are universal.

## Exact replay

BigInt functional graph transfer for d=1,3,5,7,9,11,13,15,25,101,1001. At r=6 and18 it agrees with the independent exhaustive pattern counts, 4032 and 63191384064. Other outputs:
```
r=30 : 989974301069279232
r=42 : 15510460864850082083635200
r=54 : 243084711824158281711273300197376
r=66 : 3807455950130371709553580072219390771200
r=78 : 59666692926912069154408246298429229255408746496
r=90 : 935291819284683909048209258162882104255427662382628864
```
At r=606 364-digit count and at r=6006 3602-digit count. Exact integer computation, no chirality pattern or graph enumeration. The earlier R=42/6006 constants arise here as genuine depth labels, not new numerical conjectures.

Archive synthesis:
- [Odd/even Catalan convolution](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/catalan-odd-even-cycle-port-kernels.md): strip the pure parity shore before cyclic gluing.
- [27/125 affine incidence ports](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/27-125-affine-lift-and-octahedral-ports.md): genuine two- and three-axis controls arise from different physical lifts.
- [Triple-fiber marked Burnside](https://github.com/eliottcassidy2000/math/commit/f8515f29dd4da93e02c70f23a5270f38a7058d87): retain actual port labels rather than scalar cycle count; absorb whole leaf data before tracing.

Combined with the odd-k theorem, this covers all k not divisible by4, including the new mixed 6|k but 4∤k case. General k divisible by4 can have both retained even-shore relays and requires another recursion; no claim of complete all-depth aggregate count. Full graph isomorphism is already resolved by two moments in this family, so this is a finer classification of the raw cubic quotient only.
