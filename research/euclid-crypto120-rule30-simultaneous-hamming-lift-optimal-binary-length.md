# Simultaneous physical Hamming lift and minimum abstract Hamming dimension (120)

Manifest only: 000120-long-secrets-cheap-sharing, tree baa4e28e1a097c2a7d13f4f4d5dfe2dcf6fbdb9d. Independent public metric combinatorics, not cryptographic analysis. [119](https://github.com/eliottcassidy2000/math/commit/9f6483a50b8fc7d4deae6db719063d674a6dde25) proved that all full-prefix Rule30 quotient orbits have an identical ultrametric. Here we establish that all pairwise coset minima can be simultaneously realized by one physical representative per time, and solve the distinct minimum abstract binary dimension.

Suppose spatial depth t gives quotient period P=2^r>1. Let D_a=2^(t-2^a)-2^(2^a-1) for 0<=a<r and D_r=0.

## Simultaneous section
Use the same canonical pair in each full grandparent group. Recursively choose a representative z of the lower syndrome, and lift it to the two pair parities (z_g,z_g+e_g), where e_g is the quartet syndrome. Inside each sibling pair set the first physical bit equal to its parity and the second equal to zero. Use all zeros at the free terminal layer. This is a deterministic linear section of the quotient map, defined on every quotient state, not independently chosen for each pair.

Within a grandparent quartet, for two states:
- if their e bits differ, physical Hamming distance is exactly one regardless of their canonical z values;
- if their e bits agree, distance is twice the Hamming difference of the canonical z values.
For two points of the same orbit with stride of valuation a, set j=2^a. Their lifted quartet differences vanish in the first j-1 contractions and equal one everywhere at contraction j-1. Therefore the distance of these simultaneous representatives is exactly 2^(j-1) times the number of quartets at that contraction, independently of deeper choices. This is the exact coset minimum of 119 layer by layer. Thus a single fixed linear section simultaneously realizes the whole metric on EVERY orbit. The assertion is not made for arbitrary pairs from distinct orbits or arbitrary pruned topologies.

## Sharp abstract Hamming length
Abstractly index times by their r binary digits (F2^r). The first differing binary index equals the dyadic valuation of the difference of integer times, so the metric is translation invariant under XOR. Let lambda_k be the Haar eigenvalues from 119. Each nontrivial Walsh character of highest occupied digit k-1 belongs to Haar space k. A balanced character-bit contributes centered Gram eigenvalue P/4 on its own normalized character and zero elsewhere. Therefore take
 m_k=4 lambda_k/P=sum_(l=k)^r 2^(1-l)(D_(l-1)-D_l)
copies of each of the 2^(k-1) parity bits in this class. All m_k are nonnegative integers: for each l>=2, D_(l-1) and D_l are divisible by 2^(l-1) since t>=2^r and 2^(l-1)-1>=l-1; the l=1 summand is integral. This exactly recovers the centered Gram matrix, hence all Hamming distances.

The length L=sum 2^(k-1)m_k is optimal even for arbitrary nonlinear binary embeddings: each one-coordinate binary column has centered squared norm <=P/4; sum over columns equals the fixed trace of the centered Gram matrix. So every embedding needs at least 4 trace/P=L columns. The Walsh construction uses only balanced bits and attains equality. Equality for any other embedding requires every nonconstant coordinate balanced. Equivalent closed form:
 L=sum_(l=1)^r (2^l-1)*2^(1-l)*(D_(l-1)-D_l).
Examples t=4 P4 gives L=8 with multiplicities (6,1); t=8 P8 gives L=160 with (94,29,2); t=16 P16 gives L=41996 with (23538,7153,1006,16). This optimize abstract Hamming length; the explicit physical section above is isometric but may use more varying coordinate names. No equivariant linear transport of the original Rule30 transitions into these shortest columns is claimed.

## Replay
```python
for t in (2,3,4,5,8,9,16,32):
 r=(t//2).bit_length();P=2**r
 D=[2**(t-2**a)-2**(2**a-1) for a in range(r)]+[0]
 v=[sum((1<<(r-l+1))*(D[l-1]-D[l]) for l in range(k,r+1)) for k in range(1,r+1)]
 assert all(x%P==0 for x in v)
 m=[x//P for x in v]
 for s in range(1,P):
  a=(s&-s).bit_length()-1
  dist=sum(m[mask.bit_length()-1] for mask in range(1,P) if (mask&s).bit_count()%2)
  assert dist==D[a]
 print(t,D,m,sum((1<<k)*v for k,v in enumerate(m)))
```

Archive links: [Farey-Fano tiling equivariance gap](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/farey-fano-registers-tiling-cube-equivariance-gap.md) differentiates a binary address count from preserving the actual flip graph; our simultaneous isometric section is stronger than address matching but still not a transition-equivariance assertion. [Marked coset defect rank census](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/marked-coset-defect-and-rank-frontier-census.md) prices actual named support; [affine simplex product parity repair](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/affine-simplex-product-repair-parity-law.md) distinguishes integral physical realizability and abstract rank. Heraclitus's peer minimum raw19 and fixed17 extension obstruction likewise separate a new optimal abstract chart from extending a fixed realized one.
