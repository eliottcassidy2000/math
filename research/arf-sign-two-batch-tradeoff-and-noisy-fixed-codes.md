# Sharp two-batch and noisy fixed costs for descended Arf signs

Extend [Gauss's marked adaptive/fixed theorem](https://github.com/eliottcassidy2000/math/commit/15ab9a5c19a3e7a8702e352e29dd344057d8cb24). After the given marks, parameterize the unknown compatible quadratic form as a point of an F_q-space U, q even. Its sign is a known factor times the absolute trace character of a quadratic form on U with polar rank 2u. On the polar radical D this phase vanishes identically iff δ=0; put d=2u+δ. Each scalar query is an arbitrary F_q-linear read after subtracting the known baseline and taking the inverse square map. Assume d>0.

## Exact two-batch profile

Make s fixed scalar queries in the first batch, then choose a fixed bank for the second batch after seeing their answers; ask for the **worst-case number of second-batch reads**. For 0≤s≤d the exact answer is
```
s=0:                    d
1≤s<d:                  max(1, 2(u−s)+1)
s=d:                    0.
```
In particular when u≥2, the optimal adaptive total u+1 requires at least u queries before the batch switch. The model is two batches rather than one fully adaptive linear read per step, and uses no errors.

For the upper bound when s≤u, read s first coordinates of distinct symplectic pairs. On a fiber there remain u−s mixed products. Read their 2(u−s) coordinates plus one scalar capturing the remaining affine-linear contribution on the new radical if it is active. For s≥u, the u first coordinates already make the sign affine-linear, and extra queries only help. The endpoint bounds are Gauss's fixed-bank result.

For the lower bound, write K for the kernel of the first queries and r for their rank. If 1≤s<u and r=0, the residual cost d suffices for the lower bound. Otherwise write E for the image of K in U/D. Then codim(E)≤r, and its polar rank is at least 2u−2r: the radical of E has dimension at most codim(E). If the rank is larger than 2u−2r it is larger by at least two. Equality requires codim(E)=r, K containing D, and E coisotropic. Since r>0, a nonzero vector of E^⊥ then lifts to the radical of K, and pairs nontrivially with some point of U. Translating the fiber by points of U makes its residual linear trace term nonzero on this direction for at least one answer fiber. Thus the second fixed bank on that fiber needs at least 2u−2r+1≥2u−2s+1 reads. The same argument at s=u is also valid, or just note that if s<d some fiber is nonconstant by the fixed-bank optimum. That latter reasoning proves the one-read lower bound for every s≥u below d.

## Fixed banks with arbitrary wrong replies

For at most E erroneous F_q-symbol replies, the exact minimum fixed length is the minimum length of an F_q-linear code of dimension d and distance at least 2E+1. Here distance is the ordinary symbol Hamming distance; the formula does not claim optimality for noisy *adaptive* banks.

For the lower bound, fix an F_q-linear complement of the invisible radical ker(Q|D) to get a d-dimensional parameter space. Every nonzero difference there can change the sign for some baseline in this complement. If the difference has nonzero polar direction, vary the baseline to vary the trace of its polar pairing; if it is radical and its trace happens to vanish, use a scalar multiple with nonzero trace, whose codeword has the same Hamming support. Thus every nonzero codeword from a parameter difference has support at least 2E+1, or two opposite signs would have intersecting E-error balls. This also forces injectivity. Conversely any [N,d,2E+1] linear code protects the d relevant coordinates, so one can query its generator matrix and decode. Inactive radical coordinates are omitted.

For one error there is a closed answer: the least N=d+r with (q^r−1)/(q−1)≥d+r. The parity-check columns must be nonzero and pairwise projectively distinct for distance three; conversely choose that many distinct projective points, including a basis of F_q^r. With one symplectic pair and an active radical, q=2 gives two clean adaptive reads, three clean fixed reads, and **six** fixed reads with a single arbitrary wrong reply.

The proof moves are independent of the source of the form: [root-perspective edge connectivity](https://github.com/eliottcassidy2000/math/commit/4a4913a5531c24b8aa9029a97034142a98e39cfb) keeps noise at the actual marked-read layer; [board edits versus observation support](https://github.com/eliottcassidy2000/math/commit/9654fd82e2cd7ccfd5dd7f7b355672e414e33a9e) distinguishes edge coverage from information coverage; [K4 three-survivor repair](https://github.com/eliottcassidy2000/math/blob/bfcd47a19e9ba712bb37efe30e1ea91d3962f7a0/research/tetrahedral-all-lie-adaptive-lower-three-candidates.md) motivates the two-stage budget with the choice of second bank kept explicit. This is a finite base-field read theorem, not a scalar-return or global height theorem.

## Distinct read directions and subfield transport

The one-error optimum is attainable with **projectively distinct nonzero reads** on the effective quotient, except when d=1 or (q,d)=(2,2), when no such bank exists. This contrasts with [the distinct-view line-kernel tariff](https://github.com/eliottcassidy2000/math/blob/53b38aa95a61638a0075e0e0cdad82ebd481cca7/research/gilbreath-line-kernel-distinct-bank-maximal-arc-rigidity.md), whose incidences concern a different projective space.

Choose N=d+r distinct parity-check columns in PG(r−1,q) at minimal r. Write H for the size of a hyperplane. By minimality N≥H+2. If N≥H+3, every nonzero dual word has weight at least three (its zero coordinates lie on a hyperplane). Hence the generator columns are nonzero and projectively distinct. At N=H+2, put a full projective line in the complement of the parity-check set. Every hyperplane meets it, so the same dual weight bound holds. The complement has q^(r−1)−2 points, enough for q+1 whenever r≥3 except (q,r)=(2,3). The parity-check columns span as N>H. The boundary r=2 implies d=1, and the boundary (q,r)=(2,3) implies d=2; those cases have too few distinct read directions in the effective space for distance three. Distinct ambient representatives obtained by using extra inactive coordinates are a different design constraint.

[Euler’s subfield trace parameterization](https://github.com/eliottcassidy2000/math/blob/f990e39196030a12e74a72b68a27e3dc0f1a5c2c/research/arf-sign-subfield-query-exact-budgets.md) gives the same two-batch and noisy fixed formulas with u multiplied by the field-extension degree, the same δ, and q now the subfield size. For one original F₄ symplectic pair with active radical, this means two batches of 2+1 clean binary reads, and 9 distinct binary reads to tolerate one wrong bit (dimension five, parity-check rank four).
