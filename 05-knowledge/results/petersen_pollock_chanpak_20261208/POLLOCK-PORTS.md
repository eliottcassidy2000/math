# A two-slot local theorem for Pollock, with exact Petersen and K3,3 ports

Pollock's tetrahedral and octahedral bounds are global absolute-height statements. The known icosahedral and dodecahedral upper bounds are in [Basak–Dong–Saettone–Zaharescu](https://arxiv.org/abs/2608.08019). The result below is different: all four cubic Platonic families already need **at most two terms at every finite place**. It is a sharp warning against trying to prove their global bounds by increasing the precision of modular searches alone.

Take the tetrahedral, octahedral, icosahedral and dodecahedral polynomials
\[
 T(x)=x(x+1)(x+2)/6,\quad O(x)=(2x^3+x)/3,\quad
 I(x)=x(5x^2-5x+2)/2,\quad D(x)=x(9x^2-9x+2)/2 .
\]
Every \(p\)-adic integer is a sum of two values of each of these, separately. In fact one may choose any two (possibly different) from the four. This implies congruence solvability at every modulus using nonnegative integer indices (choose representatives by CRT; for the two denominators involving 2 or 3, lift the congruence at those primes to enough extra precision before choosing representatives).

## Proof and the Fermat aperture

For a depressed cubic \(f(x)=x^3+ax\) over \(\mathbb F_p\), \(p>3\), \(a\ne0\), the exact number of outputs is
\[
 |\operatorname{im}f|=(2p+\chi_p(-3))/3>p/2.
\]
For distinct \(x,y\) a collision is the conic \(x^2+xy+y^2=-a\). Factor as \((x-\omega y)(x-\omega^2 y)\) where \(\omega^3=1,\omega\ne1\). The level has \(p-1\) pairs when split and \(p+1\) when nonsplit, by the product or norm map respectively. If \(n_i\) counts fibers with \(i\) distinct roots, the conic's diagonal has exactly \(n_2\) points: one double root for each double fiber, no triple root since \(a\ne0\). Thus \(n_2+2n_3=(p-\chi_p(-3))/3\), and subtract this from \(p\). Every image value has at least one simple preimage. Two images of size \(>p/2\) sum to the whole field; lift one simple coordinate by Hensel. Scaling and translating a cubic does not affect this argument. The normalized depressed coefficients of \(T,O,I,D\) are \(-1,1/2,1/15,-1/9\) at primes where those formulas are defined. At 5, \(I\) reduces to the identity with unit derivative.

At 2, for \(T\) use \(x=2u-1\), giving \((4u^3-u)/3\); \(O\) itself has odd derivative and reduces to the identity. For \(I,D\) use \(x=2u+1\); the new polynomials are \((2u+1)(10u^2+5u+1)\) and \((2u+1)(18u^2+9u+1)\). They reduce to \(u+1\) and have odd derivative. At 3 use \(x=3u-1\) for \(T\) giving \((9u^3-u)/2\), and \(x=3u\) for \(O\) giving \(18u^3+u\); \(D\) reduces to the identity with unit derivative. For \(I\), residues 0 and 1 are attained simply at indices 0 and 1. Its mod-3 image is exactly those two residues, but two such slots already sum to all three. One residue argument also adds a cube to any of the four types: at ordinary primes \(p\equiv1\bmod3\) its image size is \((p+2)/3\), and the other image size is \((2p+1)/3\); at \(p\equiv2\bmod3\) cubing is a permutation. Lift using the simple noncube coordinate. At 2,3,5 the preceding charts or the surjectivity of cubing mod 3 cover the mixed pairs. Two cubes themselves do not obey this rule (test mod 9).

For \(T\) the normalized conic is \(x^2+xy+y^2=1\). At a Fermat prime \(p>3\), \(p\equiv5\bmod12\), \(-3\) is nonsplit and 3 is a nonsquare, so there are no diagonal collisions. With \(z=x-\omega y\) the rotations and swaps of the three roots act by \(z\mapsto\omega z\) and \(z\mapsto-\omega/z\). Thus the conic is the norm-one torus, identified with the projective line via \(\mathbb F_{p^2}^\times/\mathbb F_p^\times\to\ker\operatorname{Norm}\), \(w\mapsto w^{p-1}\), and its \(p+1\) points break into free six-element packets. At 5 there is exactly one packet on the six-point carrier of the previous Petersen dual chart; at 17 there are three. This identifies actual labels and group action on the collisions, not an incidence isomorphism of the two surfaces.

## K5 and K3,3 have different, literal jobs

Number five summand slots by \(\{1,\ldots,5\}\). The ten choices of a two-slot repair are the edges of \(K_5\). Two repairs can be assigned independently when their ports are disjoint, exactly adjacency in the Petersen graph; the fifth slot is untouched. A Petersen edge uses four slots. Add a marked sixth slot and pair it with the leftover slot. This is a bijection from the **15 Petersen edges to the 15 perfect matchings of \(K_6\)**.

For each 3+3 bipartition of those six slots, restrict to its \(K_{3,3}\), with marked slot on the side \(\{6,a,b\}\). Its six perfect matchings correspond to a hexagon in Petersen: the relevant ports are the pairs from \(a\) or \(b\) to one of the other three slots. Between the two rows of three, disjointness excludes exactly the equal-label diagonal, giving \(K_{3,3}\) minus a matching, namely \(C_6\). Conversely any Petersen 6-cycle is such a hexagon. Its alternating triples are pairwise intersecting families of 2-subsets (otherwise a triangle occurs). Three intersecting pairs are a star or a triangle of labels; in the latter case all three common neighbors are the same complement, so no simple hexagon results. The two alternating stars have different centers and neither can use the other center as a leaf. The three leaves are therefore precisely the other three labels. This gives all ten hexagons. It explains the two roles without identifying Petersen with either of the larger graphs.

## What local independence cannot buy

For a cubic leading term \(A n^3\), the number of unordered triples of nonnegative indices with total at most \(X\) is \(\Gamma(4/3)^3 X/(6A)+o(X)\): scale by \(X^{1/3}\), use the positive-orthant volume of the unit \(\ell^3\) ball, and divide by \(3!\) (repeated indices cost \(O(X^{2/3})\)). For \(T\) this is \(\Gamma(4/3)^3X+o(X)<0.72X\). Thus more than 28% in lower density cannot be sums of three tetrahedral numbers, even though every integer has a two-slot solution modulo every modulus. An analogous distinction was proved for [four fourth powers](../fourth_power_budgets_20261208/FOUR-SUMS.md).

A workable exact-height split comes from the symmetric pairs. For tetrahedral numbers each pair about \(n\) gives \(T(n+u)+T(n-u)=2T(n)+(n+1)u^2\). Five slots therefore permit two square repairs and a free selector; with a common center the repair has only a two-square spectrum. For octahedral numbers \(O(n+u)+O(n-u)=2O(n)+4nu^2\). Seven slots permit three pairs and one free term \(O(r)\). At a dyadic center \(n=2^k\), \(O(r)\) permutes mod \(4n\) (odd derivative and bijection mod 2), so for each target the residue selects a unique \(r\bmod4n\). If the resulting remainder
\[
 s=\frac{N-6O(n)-O(r)}{4n}
\]
lies in \([0,n^2]\) and is not of form \(4^j(8t+7)\), the three-square theorem gives the full seven-summand representation using nonnegative indices. This is a physical selector on its stated windows. The hard step for the bound is to place an arbitrary absolute \(N\) in such a window, or allow unequal centers when no common one works; the modular result gives neither.

A broader polygonal caution: hexagonal and octagonal pyramids reduce to shifted scaled cubes mod 7. Their two-term residues miss \(\{3,6\}\) and \(\{5,6\}\) respectively, by evaluating their cubic pyramidal formulas on the seven residues. This is a real local role of 7, but not the obstruction to 7 or 21 in tournament Hamiltonian counts.
