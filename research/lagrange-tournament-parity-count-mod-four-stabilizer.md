# Counting odd tournament scores modulo four retains the whole parity-count symmetry group

On the n-vertex tournament cube, let b be the vector of outdegree parities and observe just |b| modulo 4. Since |b|≡M=binom(n,2) mod 2, this is a single bit for n≥3. The result below is a further coarsening of Hadamard's full parity-count partition and of the K4 exclusive-extreme observer.

**Theorem.** For n≥3, n≠4, both the value stabilizer and the unlabeled partition stabilizer are
```
C₂^(M−n+1+[n even]) ⋊ S_n.
```
The translations are precisely edge flips whose incidence boundary is zero, or, when n is even, the all-one vertex vector. At n=4 the group is the exceptional C₂⁴⋊(C₂ wr S₃) of order 768. At every n these two cells are unequal in size, with absolute probability difference 2^(−floor((n−1)/2)).

Write b=Bx+c over F₂, where B is the edge-vertex incidence matrix, x the edge bits and c the fixed parity vector for the reference orientation. On the fixed parity slice, |b| mod 4 is equivalent to
```
q(b)= Σ_{i<j} b_i b_j.
```
Because B maps onto the even-weight vectors, the difference of the two cell masses under the uniform edge cube is the signed binomial sum over weights w≡M mod 2, divided by 2^(n−1). For even w the sign is the real part of i^w, and for odd w it is the imaginary part. Hence that sum is the real or imaginary part of (1+i)^n according to the fixed parity. It is nonzero and has the asserted normalized magnitude (for even n the relevant trigonometric factor has magnitude one, since M≡n/2 mod 2). In particular a partition symmetry cannot exchange the two labels.

## Polarization sees the line graph

Polarize q(Bx+c) over F₂. On even vertex vectors the polarized form of q is the ordinary dot product, so the polarization matrix on edge coordinates is B^T B. Two distinct edge slots pair to 1 precisely when they meet, and diagonal entries vanish. This is the adjacency matrix of the line graph of K_n. Any signed coordinate symmetry must preserve it, because translating the edge bits contributes only an affine-linear term to this quadratic polynomial. For n≥5 every such coordinate permutation is induced by a vertex relabeling: the full stars are exactly the maximal cliques of size n−1. For n=3 every permutation of the three edge slots also comes from a vertex relabeling.

Strip off the natural signed lift of the vertex relabeling, which preserves the observable, leaving an edge translation a. Let d=Ba. On the fixed parity slice translating changes the bit by q(d)+b·d. For it to be independent of b, d must be constant as a vertex vector, since the differences of b span the even vectors. The zero vector always works. All-one is possible only for even n, and then the change is binom(n,2)+M=0 in F₂. This yields the theorem off n=4, since rank B=n−1.

## The tetrahedral exception

At n=4 the zero-bit cell is all b of weight 0 or 4, exactly the affine code with Ba in span(1) after centering at an all-even orientation. The restriction is equivalently a∈ker(B^T B). Thus every automorphism of the octahedral line graph preserves that centered code. Its coordinate group is C₂ wr S₃, from the three opposite-edge pairs. Together with the four-dimensional translation kernel this gives order 768. This recovers the peer's exclusive source/sink exception from a single polynomial observer that exists at all n; it is not an exception for the full count rather than the residue.

The [cut/cycle archive](https://github.com/eliottcassidy2000/math/blob/484e61c81f70e3a2a9fbfed08d68f6807c394ff5/07-reflections/tournaments-and-even-graphs.md) supplies the incidence language, but the argument uses no direct-sum assertion in even order. The [full-frame sign census](https://github.com/eliottcassidy2000/math/commit/acb7bdb217ec581008dcb5906d95a14be6a13b64) illustrates why the sign of a finite mass difference is not decided by symmetry alone; here a binomial root-of-unity filter computes the difference. The [finite-certificate warning](https://github.com/eliottcassidy2000/math/commit/04c3f085591d54c6fc6cb6ebd8751024757b02df) is a methodological analogy: failure of the real quadratic witness does not imply a larger group, because the binary polarization gives a different witness. None of this asserts a reconstruction algorithm for tournament orientations.
