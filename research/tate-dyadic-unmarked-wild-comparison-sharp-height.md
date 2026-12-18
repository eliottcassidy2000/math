# Finite wild Tate torsion at 2: unmarked comparison and sharp height cost

The [polarized Tate boundary test](../05-knowledge/results/absolute_shtuka_integral_research_20261209/README.md) loses thickness if the coefficient prime at the bad place is dropped. The [finite tame calculation](tate-tame-finite-polarized-two-matrix-sharp-depth.md) uses two generator matrices. Here a single calculation works on the whole Galois group, even at wild coefficient 2 and without assuming the cyclotomic line is intrinsically recoverable. It yields a sharp height-dependent precision budget. This is a requirement/test for a candidate integral comparison, not a definition of absolute shtukas or a height bound.

## Simultaneous comparison lemma

Let R=Z/l^n. Two triangular representations in symplectic frames have matrices [chi(g), z(g); 0, 1] and [chi(g), z'(g); 0, 1], with the same character chi, and z,z' cocycles in R(chi). An unmarked determinant-one intertwiner exists exactly when [z']=a²[z] in H¹(G,R(chi)) for some unit a. Moreover the set of such possible a² is the usual square-unit subgroup; one can realize every successful comparison by an upper triangular intertwiner.

Write a determinant-one intertwiner as [a,b;c,d]. For every g, c annihilates z(g), z'(g), and chi(g)−1. The upper-right equation is a z(g)−d z'(g)=(chi(g)−1)b. Multiplying by a and using ad=1+bc gives a²z(g)−z'(g)=(chi(g)−1)ab. If a is a nonunit, c is a unit, so both representations are trivial and a square action suffices anyway. Conversely a successful square-class comparison gives an upper triangular intertwiner, with d=a^−1 and b chosen from the common coboundary. This is a comparison of all g at once, not separate coboundaries per generator.

By [Tate uniformization](https://people.math.harvard.edu/~ctm/home/text/others/tate/tate-unif/tate-unif.pdf) and Kummer theory, the full unmarked polarized E_q[l^n] with fixed pairing target thus compares exactly by the square-unit action on q in K×/(K×)^(l^n), including when l equals the residue characteristic. A finite cyclotomic submodule need not be named for this test.

## Exact dyadic shadows at a fixed thickness

Over Q_2, write q=2^m (−1)^epsilon 5^t, with m>0 and t in Z_2; 5 generates the principal unit group 1+4Z_2 topologically. At level n the coordinates are (m mod 2^n, epsilon, t mod 2^n). Fix the same actual integer m, set r=v_2(m), and put K=max(min(3,n), n−r). Its allowed square scalars are exactly 1 mod 2^K: the odd squares modulo 2^n are exactly the units congruent to 1 modulo 2^min(3,n), and fixing m imposes 1 mod 2^(n−r) if n>r. Thus the dyadic unit sign epsilon survives at every n≥1 (this is not the real sign of q). If t is nonzero mod 2^n and j=v_2(t)<n, the precise remaining read is t modulo 2^min(n,K+j). Indeed the orbit is t+2^(K+j)R. A zero torsion coordinate remains zero. In particular the whole fixed-thickness set has 2[2^K+(n−K)2^(K−1)] distinct polarized reports: sum 2^(min(K,n−j)−1) across j=0,...,n−1, add the zero orbit, and double for epsilon.

To recover the first s principal-unit digits uniformly for a fixed m, the least n is s for s≤3, and s+r for s≥4. Sufficiency is K≥s; necessity uses a unit t, which has the largest orbit. If the integer unit coordinate is itself highly divisible, its extra digits are visible without increasing n. This conditional read is the analogue of retaining one overlap register only when the coarse comparison needs it.

## Height can price the read, but the read does not bound height

Suppose the normalized units u=q/2^m are positive rationals A/B in lowest terms with max(A,B)≤H. Equality of reports forces equality of the dyadic signs and agreement of t mod 2^K, hence u congruent mod 2^(K+2). The determinant AD−BC for two such positive rationals has absolute value <H² unless it is zero, so 2^(K+2)≥H² suffices for uniqueness. This is a consequence of the height box, not a way to obtain it from the local datum.

The exponent 2 is sharp even for actual rational units with the same polarized report. For K≥3, let a=2^floor((K+2)/2), b=2^ceil((K+2)/2); use u=5(a+1)/(a+b+1) and v=5/(b+1). The displayed cross-determinant is 5ab=5·2^(K+2), and the two units are both 5 mod 8 (b is a multiple of 8). Therefore their principal coordinates are odd and agree modulo 2^K, exactly what the polarized report needs. Cancellation of common factors on either fraction is by odd integers only. Both heights are at most 10·2^ceil((K+2)/2). Thus as H grows the necessary and sufficient n has scale v_2(m)+2 log_2 H+O(1), with absolute additive constants in the large-height range. This is the rank-two polarized version of the two-address height/determinant test.

## Candidate-definition consequence

At the dyadic bad place, a comparison retaining only rational slopes, a residue-field Frobenius, or a sign bit does not supply the observable above. An adequate integral package must recover at least the Kummer orbit, and any claimed reconstruction at bounded height must budget the thickness penalty as well as the two-address determinant cost. Scholze's [Gestalten, Lecture IX](https://people.mpim-bonn.mpg.de/scholze/Gestalten.pdf#page=85) and [Rio survey](https://people.mpim-bonn.mpg.de/scholze/Rio.pdf#page=21) motivate the global comparison but do not enter the proof. The unresolved Stepanov step is to supply a height bound or small global section without assuming the height box.

The accompanying replay tests 9,216 fixed-thickness coordinate orbits, 8,160 two-generator comparisons via full SL₂ enumeration, and 48 cross-determinant examples.
