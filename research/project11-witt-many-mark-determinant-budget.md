# Several common Witt marks: the sharp total determinant budget

[Cauchy's cyclic result](https://github.com/eliottcassidy2000/math/blob/b906b6092085492ce659e8f6a1f57bc972da0b1f/research/project11-witt-cyclic-punctures-many-mark-sharp-geometric-threshold.md) gives the projective threshold for rank-one missing quotients. The same threshold holds for **the sum of the missing generator ranks**, not just the number of punctures, with nonlinear higher-rank failures.

Fix one finite unramified truncation R_m of residue size q, one product P=VA and punctured products P_i=V_i A. Write r_i for the minimal generator number of P/P_i. Suppose every puncture can be repaired on its own with one scalar from V. For any s≥1:

    if  Σ_i r_i < 1+q+⋯+q^s,
    then s common scalar marks in V repair every puncture.

Here repair means P_i+Σ_j v_j A=P simultaneously for all i. Any lift of the successful residue marks to the supplied truncation works. The total budget is best possible over all missing-quotient ranks since Cauchy's genuinely common rank-one fixture at equality defeats s marks. This does not assert sharpness for each prescribed rank vector.

## Polynomial restriction lemma

Let f be a nonzero form on an n-dimensional F_q space, n≥s. If deg f < 1+q+⋯+q^s, there is an F_q s-space W on which its restriction as a **polynomial** is nonzero. For n=s there is nothing to do. When the current dimension is k>s, an identically zero restriction to a hyperplane with defining form ℓ means ℓ divides the current polynomial. Distinct projective ℓ's are nonassociate primes. There are 1+q+⋯+q^(k−1) hyperplanes, more than the degree, so some hyperplane has nonzero restriction. Descend. In dimension s+1 the bound is sharp: the product of all distinct linear forms up to scalars vanishes identically on every F_q s-space. This product is a scalar multiple of the Moore determinant det(X_j^(q^i))_{0≤i,j≤s}: it has the same degree, is nonzero by its distinct monomials, and each linear factor divides it.

It matters that we preserve a polynomial and **not a nonzero point value at every step**. For example the nonzero binary form XY(X+Y) vanishes at every F₂ point of its plane but is nonzero on that plane as a polynomial. This is exactly the difference between finding one actual mark and spanning enough marks to test an entire plane.

## Apply to Witt repair

Reduce the candidate module V modulo pV. For each i with r_i>0 use the matrix of the bilinear multiplication map into (P/P_i)/p(P/P_i). Its entries for a candidate v are linear in v. Choose one nonzero maximal minor f_i using an individual repair. The product f=Π f_i is nonzero, homogeneous of degree Σr_i. If dim(V/pV)<s, a residue basis already works. Otherwise restrict to a surviving W of dimension s as in the lemma and lift a basis w₁,…,w_s to V. If for some i the combined residue images of w_j A did not fill the missing quotient, all matrices M_i(w_j) would have images in a common proper subspace. The same would hold for M_i(Σ X_j w_j) over the rational function field, forcing its chosen minor to be identically zero, a contradiction. The lifted images therefore span every missing quotient by Nakayama.

One may find W by trying at most D+1 candidate hyperplanes at each restriction step, where D=Σr_i, and retaining the first on which all chosen minors remain nonzero as polynomials. The guarantee is on the number of candidate restrictions, not the cost of multivariate identity testing. In particular over F₂ two marks are guaranteed for any total missing-generator weight up to six, such as three rank-two omissions or two rank-three omissions, provided each puncture admits its own one-mark repair. No counting of rank-one annihilators per quotient is needed.

For context, [the formalized Moore determinant and linearized-polynomial identities](https://www.cslib.io/cslib-frontier/CslibFrontier/Foundations/FieldTheory/OreStickelbergerRabin/MooreAndLinearized.html) describe the same projective threshold on the polynomial side. The restriction proof above uses no ideal-generation theorem. The smaller [one-mark pencil result](https://github.com/eliottcassidy2000/math/blob/091829231bb164153a8a6b88fc156e4ed962221a/research/project11-witt-higher-rank-repair-pencils.md) supplies examples of genuinely nonlinear repair loci in a single wide chart. No step transfers a mark to a different prime or proves that these quotients occur in the released global construction.

## Three archive comparisons

- [Syracuse de Bruijn-window audit](https://github.com/eliottcassidy2000/math/blob/6504dfcf9f85d16f573badb5422c14cad210a1e9/04-computation/experiments/syracuse_transfer_finite_section_20261027/audit_S65/AUDIT.md): an explicit permutation keeps the same finite-section carrier during re-indexing. Here restriction stays inside the original candidate space rather than changing the comparison.
- [Complementary Berggren observation lag](https://github.com/eliottcassidy2000/math/blob/a9b1c7410825222bc9d22d3e474d0416e174132b/research/berggren-pythagorean-moore-observer-lag.md): a readout can be constant even when the underlying orbit already moves. The polynomial/point gap above is a different exact example of that distinction.
- [Primitive-port Egyptian fraction replay](https://github.com/eliottcassidy2000/math/blob/cadd06015a0e8e7b8361be99064c67a0e9c7dbb5/research/erdos_straus_primitive_port_geometry_replay_20261213.cjs): retain all local split equations before counting the admissible assignments. Here the product of marked minors is the simultaneous certificate, not a product of success probabilities.
