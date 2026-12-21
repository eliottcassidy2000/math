# One Pascal–Walsh flip repairs the ten-name frame, but not its fourth moments

This answers a construction question prompted by the supplied approximate-Hadamard headline (not used as a premise) and the archive's [weighted ten-name 16–18 bracket](https://github.com/eliottcassidy2000/math/blob/24cff762addc9021ca530d1fa36306e11f1d454c/research/heraclitus-ten-name-weighted-slab-frame-sixteen-lower-bound.md). The construction has 90 pairs, so does not improve the small-support bracket. Its exact structure shows what the Lucas/Walsh method itself preserves.

Label the 16 dyadic positions by F₂⁴ and delete six distinct labels D with XOR zero, for instance the union of the nonzero vectors of two complementary 2-planes. Let L be the ten retained names. The fifteen unordered pairs of D have all fifteen nonzero differences exactly once: a collision between distinct pairs would give four distinct deleted names summing to zero, forcing the remaining two equal. Hence each nontrivial Walsh character χ has |Σ_D χ|=2, by squaring the sum. The Lucas/Pascal containment array supplies these character rows by tensoring the binary sign character. Every nontrivial row restricted to L has six entries of one sign and four of the other. Choose a nontrivial row uniformly, choose a majority entry uniformly, and flip it.

Writing h_i for the uncorrected character at name i and s=Σ_L h_i/2=±1, the expected repaired product on i≠j, conditional on the row, is (2/3)h_i h_j−(s/6)(h_i+h_j). Under uniform nontrivial characters E[h_i h_j]=−1/15, and E[s h_i]=(1−9/15)/2=1/5. Thus the repaired product average is exactly −1/9 off diagonal, and the spins are balanced. This gives covariance (10/9) times the projection to the zero-sum space.

A naïve compression without repairs is impossible more generally. If q/2<n<q and L has n labels in F₂^k of size q, every nonzero difference occurs in L. A weighted character-only tight covariance would force every nonzero Fourier correlation of the character distribution to be −1/(n−1), which by Fourier inversion gives mass (n−q)/(q(n−1)) at the trivial character, impossible.

## The fourth-order defect is explicit

For four distinct labels T⊂L put d=⊕T and h=|(d+T)∩L|. Conditioning on the chosen majority flip gives (1/3)χ(d)−(s/6)Σ_(x in T)χ(d+x). For any v, E[sχ(v)] is 1/5 in L and −1/3 outside it. Hence the repaired fourth moment is 1/5 when d=0 and (9−4h)/45 otherwise.

The d=0 class contains 15 quartets: for each nonzero translation there are three opposite pairs in L, choose two, and divide by three because each parallelogram has three pairings. For d≠0 the four-set L minus (L+d) is the unique case h=0 and has XOR d: L has XOR zero and L∩(L+d) is three opposite pairs of total XOR d. These are fifteen more quartets. To see that h is even, split D into two triples of equal XOR s₀ and translate by s₀. They become the nonzero vectors in two complementary planes, so D is the level-one set of the quadratic Q(u,v)=1[u≠0]+1[v≠0] over F₂. For T⊂{Q=0}, polarization gives Σ_(x in T)Q(x+d)=0 since ΣT=d. Translation of labels does not change the assertion. Also h≤3 for d≠0: the six points of L∩(d+L) occur in three opposite pairs, and T of XOR d cannot contain an entire one of those pairs (the other two names would be equal). Thus the remaining 180 quartets have h=2. The moments are therefore 1/5 on 30 quartets and 1/45 on 180, while a uniform balanced ten-name row has moment 1/21 on each quartet.

## The intrinsic ten-name quotient

The deleted six labels form an affine circuit, so their permutations extend uniquely to affine permutations of F₂⁴. Triple XOR labels in D correspond to the ten opposition pairs of triples: complementary triples agree, while a collision between different partitions would force a two- or four-point zero sum. A nontrivial Walsh row has a two-name minority on D, and its majority on L is exactly the six partitions crossing that pair. The one-flip choices are thus the 90 flags (minority pair, crossing triple partition), not an accident of the count. The 90 are distinct even projectively: rows from different characters start at distance 4 or 6 on L, and two flips can neither make them equal nor opposite. Different flips of the same row differ at two positions.

This is a precise Lucas/Pascal repair that matches the ten-point opposition atlas and kills the quadratic mode, but a fourth-order read still sees a structured deviation. It neither claims an approximate-Hadamard result at a different order nor solves the minimum-weighted-support question.


## All dyadic sizes from a nonsingular quadratic

There is an exact integral Sierpiński factorization behind the starting rows: put P_{a,c}=1[c⊆a] on binary addresses, the Lucas/Pascal containment matrix. Then H_{a,b}=(-1)^{|a∩b|}=Σ_{c⊆a∩b}(-2)^{|c|}, so H=P diag((-2)^|c|) Pᵀ, literally an integral product of Pascal patterns.

On V=F₂^(2r) with r≥2 let L be either level set of a nonsingular quadratic, of size n=(q±√q)/2, q=4^r. Every nontrivial character restricted to L has an imbalance of absolute A=√q/2: the sum of (-1)^Q has magnitude √q by squaring and orthogonality, and translating Q by the symplectic dual of a direction proves the same for that direction's twisted sum. Select a nontrivial row and flip uniformly k=A/2 of its M=(n+A)/2 majority entries. Let s be the majority sign, p=k/M, p₂=k(k−1)/(M(M−1)). The repaired pair expectation conditional on the row is
```
(1−2p+p₂)h_i h_j + (−p+p₂)s(h_i+h_j) + p₂ .
```
Character averaging gives E h_i h_j=−1/(q−1) and E s h_i=(q−n)/(A(q−1)), so all off-diagonal means are equal. Exact balance forces their value −1/(n−1). This is a uniform law on repair operations, not a claim about minimum support at these sizes.

For the initial ten-name case the 30 quartets with fourth moment 1/5 form an affine S₆-invariant set. S₆ is transitive on the 90 repairs, so each repair has sum of sign products over these quartets exactly 6. A uniform balanced row instead has expectation 30/21=10/7. Thus **no weighting of the 90 repaired rows** can match the full balanced fourth moments. This is an exact witness that the surviving fourth mode cannot be removed within that repair family.
