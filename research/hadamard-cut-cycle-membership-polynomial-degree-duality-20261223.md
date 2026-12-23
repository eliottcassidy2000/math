# Cut and cycle membership have different polynomial degree scales

Circular pass 47, directory 000209. Source intro gives probabilistic degree of real OR; source 000207 gives real parity correlation bound. These stated results are used as premises in this graph application, not independently verified.

For n-site complete graph let M=binom(n,2), binary edge cube F_2^M, cut space C and cycle space Z=C^perp. For any binary linear subspace L the real polynomial indicator of any affine coset of L has exact degree
```
max { |u| : u∈L^perp }.
```
Indeed its Walsh expansion is |L|/2^M times the sum of characters from L^perp with nonzero signed coefficients determined by the translate. On the Boolean cube the monomial expansion of a Walsh character has highest degree its support size, and the top-degree term cannot cancel with any other support of the same size. This proves the formula including all nontrivial translates.

Therefore for K_n:
```
degree 1[x∈C] = M                     if n odd,
               = M-n/2                 if n even;
degree 1[x∈Z] = floor(n²/4).
```
The first is maximal Eulerian edge set: all edges if n odd; for even n every vertex must lose an odd number of edges, at least n/2 total, achieved by deleting a perfect matching. The second is maximal cut. This is an exact cut/cycle duality, not the dimension of either space. At n=4 both degrees are four, while n=5 separates them as ten and six.

**Probabilistic degree transfer.** For any binary affine linear constraint system of codimension r>=1, choose systematic pivot coordinates for its parity equations, freeze the others to a consistent assignment, and the membership question restricts to NOR on r independent bits (possibly complemented). Thus its probabilistic degree is at least that of OR_r over the same field/error regime. If its dual space is spanned by parity checks of maximum support τ, choose a basis from those checks. Each binary parity has a real polynomial of degree <=τ. Compose with an error-ε probabilistic NOR on r failures, preserving the pointwise guarantee and multiplying degree by at most τ. In particular for cut membership on K_n, r=binom(n-1,2) and τ=3 via all triangles through a fixed root (each nonroot edge is in one such triangle). The source's OR theorem yields the same order Θ(ell log(2r/ell)) for this membership problem when error=2^-ell, 2<=ell<=r, despite its deterministic quadratic-scale degree. The factor-three comparison is exact independent of the source asymptotics.

Cycle membership behaves differently. Choose u,v and set the direct uv bit plus, for each other vertex w, the two edges uw,wv both equal to one independent bit. All other edges are zero. At w the parity is automatically even. At u,v it is exactly the parity of the n-1 chosen bits. Hence cycle membership restricts to parity on n-1 bits by degree-preserving repetition of variables. The supplied real parity-correlation bound gives probabilistic degree Ω(sqrt n) at fixed error <1/2 (averaging the pointwise guarantees over the uniform inputs makes at least one polynomial attain constant advantage). The cut membership problem requires only Θ(log n) at constant error; so the two dual spaces have genuinely different probabilistic degree scales.

For an explicit elementary upper bound for cycle membership, randomly xor the same uniform edge-mask into all inputs when evaluating the star-parity checks, correcting each star output by the known mask parity. Each of the n shifted star weights is binomial(n-1,1/2); with probability >=1-ε/2 all lie within O(sqrt(n log(n/ε))) of their means (union + Hoeffding). Interpolate parity exactly on that integer window to obtain each star check as a polynomial of that degree, then apply an independent error-ε/2 probabilistic NOR polynomial to the n check outputs. Conditional on all correct outputs the NOR guarantee applies. Thus at fixed error the upper bound is O(sqrt(n) log^(3/2)n), within polylog factors of the parity obstruction. This is a finite real polynomial construction for graph membership, not an algorithm for arbitrary OR or a proof of optimal cycle-member degree.

Archive roots: exact several-field clock degree (primitive clock versus coarse period), degree-two strands compress support (same distinction between dimension and charge), CRT second blind trade parity (hexagonal support obstruction). Shannon's score-cycle test minimax and Gauss's cut/partition reconstruction motivate using BOTH dual spaces rather than just a syndrome dimension. The boundary 4→5 is exact in the deterministic degree law; the probabilistic gap is asymptotic.
