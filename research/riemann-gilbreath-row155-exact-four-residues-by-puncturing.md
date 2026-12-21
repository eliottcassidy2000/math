# Four row-155 fault-budget phases are exact with no transient

The [76-read uniform block](https://github.com/eliottcassidy2000/math/blob/093e4a558ae30041fb5c7ab8b9cc1a9090c1ae0b/research/gilbreath-row155-uniform-period-40-exact-76-physical-reads.md) gives eventual affine periodicity. Four residue classes already have their exact formulas starting with the first block. For every integer q>=1,
```
f(40q)   = 76q,
f(40q−1) = 76q−1,
f(40q−2) = 76q−3,
f(40q−3) = 76q−4.
```
In particular the two lie-only classes t=20q−1 and t=20q−2 require exactly 76q−1 and 76q−4 reads.

Take q copies of the uniform block. For distance 40q−1 remove any one read. At distance 40q−2, remove the three reads with coordinate masks 11754, 17454 and 27076 in a *single* block. They are distinct and the exclusive OR of all three is zero. Therefore for any pair of input words the three removed read differences have even parity; at most two differ. For distance 40q−3 remove this triple and one further read. Every deleted read is an actual physical read in the published block, so this construction neither synthesizes fictitious masks nor interpolates distances.

The matching lower bounds follow from the [distance-sum and parity arguments](https://github.com/eliottcassidy2000/math/blob/8d5533c1e766c16aa4c079b907314ca8111f49f9/research/gilbreath-row155-all-lies-uniform-cut-period.md): for even d the bound is ceil(19d/10), and for odd d it is ceil((19d+9)/10). At the four displayed arguments they are respectively 76q, 76q−1, 76q−3 and 76q−4. This proves exactness without analyzing any later transient. The second disjoint zero-XOR triple (12446,21221,25211) also yields f(40q−4)<=76q−6 by removing both triples, one read above the distance-sum lower bound. That phase is not decided here.

The useful structural point is that a uniform period contains a short dependence among the *physical columns*. Puncturing along that dependence costs less distance than the number of deleted reads. Row-155 language and measurement bank remain finite; no arithmetic renewal statement follows.
