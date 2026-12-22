# Exact optimal prefix storage for jointly erasing independent 1440-phase windows

The [one-window optimum of 13/8 bits](https://github.com/eliottcassidy2000/math/blob/0db161b5ce7d2ff2c58b405ee503e3d7f6edbf87/research/gilbreath-1440-erasure-optimal-prefix-storage-13-over-8.md) does not tensorize in average cost, even though the largest class does. If each of m windows may lose one report, the exact optimal joint prefix length is the Huffman length of the following integer weights, divided by 128^m:
```
W_j = sum_{a=0}^m [j<=3^a 2^(m-a)] binom(m,a) 32^a 16^(m-a),
  1 <= j <= 3^m.
```
For two windows the mean is 25/8 bits, saving 1/8 bit over two independent optimal codes. As m grows the exact optimum is
```
m(1/4 + (3/4)log_2 3) + (1/2)log_2 m + O(1).
```
The logarithmic term is the cost of not making the component type available to the prefix decoder. This models independent, uniformly distributed switch words and a separately stored checksum; it asserts no prime occurrence.

## Separate the two components

In the [six-phase replay](https://github.com/eliottcassidy2000/math/blob/70d39243edb0057190548d4aa3845aeb53cedad1/research/gilbreath-1440-witness-152-states-six-phase-reads.md), fix all bits except 1 and 5, writing the base word u with those bits clear. The local triangle is u,u^32,u^34; the isolated local point is u^2, where ^ denotes XOR. All edges across fibers preserve these four local labels. Thus there are no edges between the 96 triangle-side sites and the 32 isolated-side sites. The isolated side is a full five-cube. The triangle side has 32 disjoint triangles, and it is 3-colorable by the [ternary checksum](https://github.com/eliottcassidy2000/math/blob/abfc27ec620ffd2015d8c367289240b2b4e3a850/research/gilbreath-1440-ternary-erasure-checksum.md); the one-window parity-offset formula applies directly. Its three color classes are balanced because each takes one vertex from every triangle. These facts, not precise details of the missing bit-4 edges, suffice for the result.

For an independent tuple of windows use the strong product of the confusion graphs: two distinct tuples are jointly confusable exactly when in every coordinate the words agree or are confusable. Fix its side pattern (which coordinates use triangles and which the cube). If exactly a use triangles, the corresponding block partitions into 32^a 16^(m-a) cliques of size N_a=3^a 2^(m-a), by using the triangles or a perfect matching of the cube. It also has a proper coloring into N_a balanced classes, by taking the product of the balanced local colorings. Different side patterns have no edges between them.

For any joint coloring and any k, its k largest classes can therefore take at most min(k,N_a) 32^a 16^(m-a) words from each side pattern. The bounds for all k are attained simultaneously by using labels 1,...,N_a in each pattern, reusing the same low labels across patterns. The resulting class sizes are W_j. Hence they majorize every coloring's class sizes. Sorting larger masses to shorter lengths and taking partial sums proves the exact prefix assertion; Huffman attains it (extra unused leaves can be dropped).

## Why the half-log overhead remains

Let A~Bin(m,3/4) be the number of triangle coordinates. The optimal checksum distribution is that of J, uniform on 1,...,N_A conditional on A. Thus H(J)=E log_2 N_A + H(A)−H(A|J). Here H(A)=(1/2)log_2 m+O(1), by the usual binomial entropy estimate (a central atom is O(m^(-1/2)), and the variance is O(m)). Also H(A|J)=O(1) uniformly. Indeed put B=floor(log_(3/2)(J/2^m)). The nonnegative integer D=A−B has a geometric upper tail uniformly in A, because P(J<=N_A(3/2)^(-k) | A)<= (3/2)^(-k). Thus D has uniformly bounded mean and entropy, and H(A|J)<=H(D). Binary prefix length is between H(J) and H(J)+1.

## Replays

For the graph split, reconstruct E from the published six-coordinate vector lists M by joining projected vectors of different words that differ in one coordinate:
```python
assert len(E)==392
D={u^2 for u in range(128) if u&34==0}
assert all((u in D)==(v in D) for u,v in E)
assert {(u,v) for u,v in E if u in D} == {
    (u,u^d) for u in D for d in (1,4,8,16,64) if u<(u^d)
}
```
Huffman merging on W_j gives means 1.625, 3.125, 4.6484375, 6.147705078125 for m=1,2,3,4. At m=2 the integer weights are (2304 x4, 2048 x2, 1024 x3).
