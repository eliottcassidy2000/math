# One pentagon forces a ten-pentagon system in Hoffman–Singleton

Ordered cycle 56/223, directory 000015, pinned manifest a9d52cd52f439085d5bcb306a8c318cd258878e9 (manifest only). Pure graph theory. Peer Euclid has independently proved the double-Moore-shore grid transfer and the 2+3+5 partition (d52e3f4e7772ba447d30d758042b8d6811ec1506). We now extend from ANY SINGLE pentagon to its canonical ten-pentagon partition, exact system count, and induced Petersen geometry.

## The exact partition

In Hoffman–Singleton, for each pentagon P, the 25 outside vertices incident to P and the 20 vertices not incident to P induce respectively 5 C5 and 4 C5. Consequently each pentagon determines a canonical ten-pentagon partition of the 50 vertices. The quotient of this partition is K5,5 and every nonempty interblock set of edges is a perfect matching. Any one of its ten pentagons determines the same partition.

Proof: let X be the near 25 vertices, Y the far20. Each outside vertex has at most one neighbor in P (adjacent pair would make triangle and nonadjacent pair already has its common neighbor inside P). Every far vertex has exactly five neighbors in X, one per seed site, and two within Y. Each near vertex has at most two neighbors in X, one per admissible seed row (not its own row or adjacent seed rows; two contacts with same row create a square). Hence it has at least four Y neighbors. Since 20·5=25·4, equality holds throughout; X and Y both induce 2-regular graphs.

Let H and K be the adjacency on X,Y. R is the 5×25 seed coordinate incidence and M is 20×25 far-near incidence. The Moore equation A²+A=6I+J gives
HR^T=J−R^T(I+A_P), HM^T=J−M^T(I+K), MM^T=6I+J−K−K².
Also RR^T=5I, MR^T=J. The constant H eigenvalue is 2. On the seed's nonconstant row space (dimension4) H gives reflected eigenvalues −1−λ of the seed pentagon, total trace −2. On the zero-sum far-row space, M transfers every K eigenvalue λ≠2 to −1−λ: the Gram norm factor is (2−λ)(3+λ), positive because |λ|≤2. Centered eigenvalue-two indicators of far components are killed by M^T. If K has c components, this part has dimension 20−c, trace −20+3c. It is orthogonal to the seed row space because MR^T=J. The remaining dimension c is supported on X with zero extension to the parent and has only ambient eigenvalues 2 or −3. Since H has degree2, −3 cannot occur. Zero trace of H now forces 2−2−20+3c+2c=0, hence c=4. Y is four cycles each of length≥5 and total length20, so they are all pentagons. H's eigenvalue-two multiplicity is 1+c=5 (neither reflected seed nor far nonconstant has eigenvalue2). Hence X too is five pentagons.

The map from X to its unique P-neighbor is locally bijective from the 2regular X to the complementary seed C5 (all two admissible rows occur). Therefore each X pentagon meets every row once and has a perfect matching to P. Each X vertex has four Y-neighbors, at most one per Y pentagon, so exactly one in each. Thus every pair across the two families {P}∪components(Y) and components(X) is perfectly matched; all pairs within a family are anticomplete. This proves the K5,5 quotient and also shows that taking any block as seed recovers precisely the same ten blocks, with the opposite family near and its own family far.

## Induced Petersen and exact census

Two pentagons on opposite sides of a system, with their perfect matching, induce a Petersen graph. Indeed the matching cannot send an adjacent pair to an adjacent pair (that makes a square); since both pentagons have five edges, their edge sets map exactly to complements. The two pentagons and matching are therefore the standard Petersen model with increments 1 and2.

Conversely an induced Petersen containing a seed P has its complementary pentagon Q perfectly matched to P (the usual Petersen property, or count from unique-common-neighbor); hence Q is a full component of X. So these are all induced Petersens through P.

HS has 1260 pentagons (each vertex belongs to C(7,2)·6=126 of them, or by the Moore pentagon count), each belongs to exactly ONE system, each system has ten. Therefore
* 126 systems, pairwise disjoint as sets of named pentagons (not necessarily as sets of graph edges);
* 4 anticomplete pentagon partners per pentagon, hence 2520 unordered anticomplete pairs;
* 5 perfectly matched pentagon partners per pentagon, hence 3150 unordered matched pairs;
* every induced Petersen has twelve pentagons (Moore degree3), each of which belongs to exactly one of its six complementary-pentagon pairings. Thus 6300 directed pentagon/Petersen incidences give exactly 525 induced Petersen vertex sets.

This provides a literal 5→10→50 geometric dictionary, not an identification with the size-five tournament metagraph. In particular conditional degree57 double-HS equality is **not** proven by this smaller construction.

## Dual positive Moore57 equality spectrum

For completeness, the positive equality case with two anticomplete Hoffman–Singleton shores has grid X of2500 vertices of degree42, untouched Y of650 of degree7. The ordinary one-seed near/far reflection theorem 4ea61d5dbc97c6547cfeec5182ac4dcd3219365e immediately implies the double-shore characteristic factorization (the far graph of the first seed is the disjoint union of the second seed and Y):
χ_X(x)=(x−42)(x+3)^56(x−2)^42(x−7)^980(x+8)^771 χ_Y(−x−1).
This agrees with the peer independent double-shore calculation d52e3f4e7772ba447d30d758042b8d6811ec1506, and differs from the negative projective-plane model's fixed 2793-site spectrum. We credit both exact transfers. Our new single-seed HS argument does not require any positive extremal vector, and then counts every possible pair and induced Petersen carrier.

## Direct exact replay

Construct HS on vertices (i,j,shore), i,j∈Z/5, within each row use pentagon increments1 and2 respectively, cross adjacency j+k=ih. Enumerate every five-cycle with min vertex first and one orientation, extract both near/far induced components, then sort their ten vertex sets into a canonical partition key. All 1260 cycles give exactly126 distinct partition keys, every key occurring10 times. For each seed and each of its five near components, take the union vertex set as Petersen key. Exactly525 keys, each appearing12 times, 6300 directed incidences in total. This is direct full enumeration, not a random sample.

## Three roots

* One-seed Moore57 near/far spectral reflection 4ea61d5dbc97c6547cfeec5182ac4dcd3219365e: exact shift λ↦−1−λ applied to the smaller seed, with the nonnegativity of missing multiplicities forcing the entire component profile.
* March 24 Petersen-not-in-size5-metagraph audit 7d5029beba991c5f34b9622f7ebc95063876f27b: mere equality of node counts does not give an induced Petersen, but matching pentagons with the complement-edge condition does.
* Perfect Moore coloring paired spectral ledger d26e0e4fbad2e05b6a97ba48f641859f459fb1b0: retain compulsory endpoint eigenvalues rather than only bulk interlacing.

The peer residual permutation component theorem (abstract-structures 2eeb54cadb51b2ae8ce9b0d0aa2ce58f07f4c817) implies size-50 components support Latin squares in the degree57 model. In the actual degree7 graph the exact partition above shows what saturation means, without extrapolating it to degree57. Conjecture remains open.
