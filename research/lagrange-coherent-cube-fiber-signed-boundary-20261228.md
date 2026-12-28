# The signed cubical boundary inside a coherent subset-orbit fiber

Use the [even-core description of odd coherent grid-symmetric fibers](https://github.com/eliottcassidy2000/each-problem/commit/24826f904bb219f486317e3184f6c005e94043a2). The anti-centralizer H has odd order and permutes the m labeled defect coordinates. Distinguish three objects: the cube chain coinvariants C_H, the invariant chains C^H, and the actual topological quotient of the cube by H. The following signed incidence computations refer to the first two, not to the simple metagraph or a cellular chain model for the topological quotient.

## Incidence and orbit weighting

Orient a cell [A,F] by increasing order of its free set F, with all coordinates in A fixed to 1 and the other nonfree coordinates fixed to 0. If h sends this cell to its canonical representative, multiply by the sign of its bijection on the free coordinates. This sign is independent of the choice of h because the determinant sign of any odd-order cell stabilizer is +1. The signed coinvariant incidence a_DC is computed from the ordinary cubical boundary

    ∂[A,F]=Σ_(i in F) (−1)^position(i)([A∪{i},F−i]−[A,F−i])

by orienting and collecting the face orbits D of a representative C. Positions start at zero. On the invariant signed orbit-sum basis, the coefficient of D in ∂C is (|C|/|D|)a_DC. To see this, project orbit sums to coinvariants: each projects to its signed representative multiplied by its orbit size, and projection commutes with boundary. Thus the centralizer acting on coordinates gives the entire signed pairing, including multiplicities invisible in the simple fiber graph.

Neither chain theory has intrinsic 2-primary homology in positive degrees (nor 2-primary torsion in degree zero). Average any contraction to the all-zero vertex over H, dividing by |H|, over the integers localized at 2. The contraction becomes equivariant and descends to either chain model. This does not exclude 2-primary effects when different fibers and extra edges are glued.

## The support-by-support gcd, not only the full subset

The basis 0, v=1−0, e used below splits the *whole cubical* coinvariant complex as a direct sum over H-orbits of supports S. The summand is the oriented subset complex on S under its setwise stabilizer H_S. It is therefore the support-specific number

    g_S = gcd{|O| : O is an H_S-orbit of vertices in S},

for nonempty S, that kills its homology, and its own H_(|S|−1) is exactly Z/g_S. Indeed, wedging with the sum of the basis vectors on an H_S-orbit contracts multiplication by that orbit size. A Bézout combination gives the gcd. The highest boundary is the vector of orbit sizes in the signed coatom basis, and rational acyclicity makes its target kernel rank one; division by the gcd gives the primitive generator. This recovers [the peer's full-support calculation](https://app.slack.com/archives/C0CR5PHT4LR/p1798445658389409) when S contains every coordinate, but the other supports matter in the whole cube. For example, C3 on three moving coordinates and one fixed coordinate has an acyclic full-support summand, yet the moving three-coordinate summand still contributes H2=Z/3. Such C3 fibers already occur with four pairs in the source census. This is why the existence of a fixed pair cannot by itself contract the whole oriented orbit cube integrally.

## A genuine odd torsion distinction

If H=C_p cyclically rotates exactly p coordinates, p an odd prime, then

    H_j(C_H;Z) = Z/p for j=2,4,…,p−1;
    H_j(C^H;Z) has Z/p for j=0,2,…,p−3.

In addition each has the ordinary Z from the all-zero vertex in degree zero, and there is no other homology. In particular at p=3 the coinvariant boundary out of degree 3 on the top support is multiplication by 3, so H2(C_H)=Z/3, while the topological cube quotient itself is contractible by radial contraction to the origin.

Proof. In a single interval replace its two vertex basis vectors by 0 and v=1−0. The complex splits into Z·0 and the two-term complex e→v with differential 1. The tensor cube splits equivariantly by the subset of factors using the second summand, with the usual orientation signs from permuting interval factors of degree one. The subset support S gives an exterior complex K_j=Λ^j Z^S, differential contraction with the all-ones functional. For a prime p the proper nonempty supports have trivial stabilizer and their orbits contribute acyclic complexes; the empty support gives the free Z. It remains to compute on the full support.

For 1≤j≤p−1 the full-support K_j is a free Z[C_p]-module: all proper nonempty j-subsets are free orbits, and their orientation signs can be absorbed along each orbit. Both K0 and Kp are trivial copies of Z. The contraction exterior complex is exact over Z (wedge with e_1 is a contracting homotopy), giving the beginning of a free resolution of K0, starting at K1. Thus the coinvariant homology at 2≤j≤p−2 is H_(j−1)(C_p;Z), as computed by the periodic resolution with alternating 1−h and norm. At j=1 the map to K0 is an isomorphism on coinvariants. In top degree the boundary out of Kp is a signed norm on the unique orbit of facets, so becomes multiplication by p, and the next boundary is zero. This gives H_(p−1)=Z/p and H_p=0.

For invariants on full support, the perfect complementary-degree wedge pairing identifies invariant K_j with the dual of coinvariant K_(p−j), since the cyclic action fixes the top orientation. Contraction is adjoint up to sign in those complementary degrees by the graded Leibniz rule for wedge. Applying the integral universal coefficient formula to that dual complex shifts the coinvariant torsion as stated.

These cyclic carriers occur for actual even cores. Let A be the regular interval tournament on Z/p, arcs of steps 1 through (p−1)/2, and E the ordinal sum A→A^op. The SCCs are the two blocks. On A an automorphism preserves the uniquely first vertex in each transitive out-neighborhood, namely the successor u+1, so Aut(A) consists exactly of rotations. The involution interchanging corresponding sites of the two blocks reverses E. Its ordinary automorphism centralizer is the diagonal C_p, acting by cyclic rotation on the p defect coordinates. At p=3 this supplies a seven-site coherent fiber with a literal integral algebraic 3-torsion direction. It is not a 3-torsion claim about the folded flag complex.

Archive parallels: [two-layer same-label model](https://github.com/eliottcassidy2000/math/commit/19dbd744b41c16805ccdb05856da04daeefaeb18) supplies the centralizer action without a sign twist on the bits; [time reversal](https://github.com/eliottcassidy2000/math/commit/8b9b12251840a963f8da42b0834874a26bac4b9d) is a parallel involution with a separate fixed stratum; [three growth channels](https://github.com/eliottcassidy2000/math/commit/8ffc4f868e9935cecf1ccc9cb4347137bd6e1881) distinguishes the coherent fiber from the added SC–SC edges.
