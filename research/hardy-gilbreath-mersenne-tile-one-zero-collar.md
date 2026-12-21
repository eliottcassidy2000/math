# One fixed collar returns at Mersenne block lengths

[Hadamard's five-site result](https://github.com/eliottcassidy2000/math/blob/3a43c8e0690a39ac520d48fdf006a48898f14bd2/research/hadamard-gilbreath-five-site-collar-no-fixed-length.md) rules out every fixed collar there. At block width **7**, the centered selector instead has exactly one successful fixed append length: **one**. The existence part extends to every Mersenne block length, prime or composite.

## Cyclic carry

Let b=2^m−1 with m≥3, put a single independent bit at address a in each block (2≤a≤b−3), and append one common zero to r blocks. Use half-offsets T i+y_i with T≥2, so the first difference is positive. A raised bit gives a second-difference stencil (1,2,1); the stencils from distinct marks are separated by zeros. The third row and all its successors are literally binary. The apex at depth N=br is therefore the XOR of those selectors at addresses j that are binary submasks of N.

The residues modulo b of the set-bit powers of N lie in {1,2,4,…,2^(m−1)}. Repeatedly replace two equal residues 2^j by one 2^(j+1), using 2^m≡1 at the wrap. Carrying strictly reduces the number of packets and preserves their disjoint original binary addresses. The terminal collection cannot be empty and has distinct powers. Its numeric sum is positive, at most b, and divisible by b, so it contains *every* power once. Taking the packets of the ordinary binary expansion of a gives a submask of N congruent to a mod b. Since a≠0, its largest admissible address below N is (r−1)b+a. Thus it is a real selector, and the apex splits evenly. This argument needs no primality of b.

## Seven-site center: the fixed right length is unique

Put b=7 and a=3. For a fixed right length c not congruent to 1 mod 7, take the sparse depth N with high set-bit powers whose residues are the ordinary binary expansion of R=(c−1) mod 7, with 1≤R≤6. A subset of this collection sums to 3 only if R itself is 3, in which case the only such subset is the full collection, beyond the last marked site. The sum can grow arbitrarily by taking the exponents higher in the same mod-3 classes. This gives infinitely many failed widths for every such c.

If c≡1 mod 7 but c>1, take two arbitrarily high set-bit powers of residues 1 and 2 and the low bit 4. In this case the only submask of residue 3 is N−4, above the last mark N−c−3. That also fails infinitely often. So the fixed one-bit collar supplied by the carry proof is unique for right padding.

## Exact unpadded exceptions at width seven

For N=7r−1 let (u,v,w) count set-bit powers of residues (1,2,4). A submask of residue 3 cannot overshoot the last mark. Six nonzero residues always fill the subset-sum set modulo the **prime 7**, by growth of a proper subset under nontrivial translation. For at most five bits, checking u+2v+4w≡6 gives exactly five exceptional multiplicities:
     
    (0,0,5), (0,1,1), (0,3,0), (1,0,3), (2,0,1).

The check can be replayed by listing u,v,w≥0 with u+v+w≤5 and excluding any triple for which some 0≤i≤u, 0≤j≤v, 0≤k≤w has i+2j+4k≡3 mod 7. Consequently the exact number requiring the one-zero collar below unpadded depth 2^(3K) is
   
    binom(K,5) + K² + binom(K,3) + K·binom(K,3) + K·binom(K,2).

This is another Lucas selector clock, but the decisive new mechanism is cyclic carry, not merely a shorter search over padding lengths. The results concern literal affine integer tapes and do not assert consecutive-prime realization or a leading-Gilbreath bound.
