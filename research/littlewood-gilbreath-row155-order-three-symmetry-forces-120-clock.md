# A natural order-three action rules out the row-155 ceiling

Consider the [row-155 physical masks](https://github.com/eliottcassidy2000/math/blob/093e4a558ae30041fb5c7ab8b9cc1a9090c1ae0b/research/gilbreath-row155-uniform-period-40-exact-76-physical-reads.md) and the word permutation
```
(2 3 4)(1 11 12)(15 16 17)(10 13 14)(6 18 19)
```
on zero-based word indices, fixing 0,5,7,8,9. This simultaneously rotates the three old marked triples and the two free triples. It preserves the four affine dependencies. **Any balanced uniform-distance bank invariant under this permutation has distance divisible by 120**, even with repeated reads. In particular the [distance-2240 ceiling](https://github.com/eliottcassidy2000/math/blob/785a89b5639578f3c3b94db4f4fc370a5ae8b612/research/weil-gilbreath-row155-distinct-uniform-four-pair-capacity.md) cannot be attained in this symmetry class. The no-reread upper bound in this class drops to 2160. The unrestricted ceiling does not change.

## Fixed columns and a fixed-pair residue test

Normalize each read so its bit at word 0 is zero. This convention commutes with the permutation because 0 is fixed. On a fixed column, let a be the common bit on words 2,3,4 and b,c those on the two free triples. The even circuit forces word 5 also to have bit a. Let l,r be the common bits on the two marked triples. Their dependencies force the corresponding anchor bits to equal l,r. The remaining bridge bits s,t at words 7 and 9 satisfy s+t=l+r modulo 2. In particular normalization requires r=0 because the right anchor is word 0.

Balance imposes 4(a+l+r)+3(b+c)+s+t=10. Set I=a+l+r, J=b+c, S=s+t. The only possibilities for (I,J,S) are (1,2,0) and its complement (2,0,2). In either case l+r is even. Together with r=0 this forces l=0, so only (1,2,0) remains, with a=b=c=1. Therefore there is exactly one normalized balanced fixed column, mask 15119, with 1's at {1,2,3,4,5,11,12,15,16,17}.

Now take the fixed pair (0,7). A cut orbit of size three contributes either zero or three separations, because both words are fixed. The unique fixed cut does not separate the pair. Therefore the common distance is divisible by 3, and the previously established uniform modulus 40 makes it divisible by 120. For the fixed pair (0,5) the unique fixed cut does separate, so its multiplicity must also be divisible by 3. In a no-reread bank the fixed cut is therefore absent altogether.

This is a controlled limitation on symmetry breaking: the order-four permutation used to find the basic 76-mask bank does not impose this extra factor of three. A binary optimizer run against several smaller symmetry groups and the unrestricted case did not produce a verified distance-2240 bank within its short time limits; those runs do not prove infeasibility. The order-three exclusion above uses no solver. It applies even to solutions not decomposable into smaller uniform banks.
