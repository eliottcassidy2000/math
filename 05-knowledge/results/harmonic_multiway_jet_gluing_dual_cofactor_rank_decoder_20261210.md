# A dual cofactor decoder for every multiway jet test

The exact length-two ladders of [Gauss](https://github.com/eliottcassidy2000/math/commit/9eeed6025a68b5fe9561cfda748c1170bfd43d15) and the [premature length-three mode](https://app.slack.com/archives/C0CR5PHT4LR/p1796878941344109) are instances of one residue-field algorithm. It applies to **arbitrary unequal jet lengths, arbitrary supported test subsets, and every characteristic**, for constant equidistant charts. It uses just leading degrees of explicit cofactor spans, not a Smith calculation over the valuation ring.

Let the physical nodes be pi^w u_i, for pairwise distinct constants u_i in k and w>0 over O=k[[pi]]. At node i prescribe length r_i. Put P=product_i (X-u_i)^(r_i), N=degree P. Let a family of subsets S cover all nodes; each test requires the marked data on S to come from one integral polynomial. For each S put P_S=product_(i in S) (X-u_i)^(r_i), and N_S=degree P_S. As usual, an interval of allowed degrees with negative upper endpoint means the zero space.

## Decoder

For d>=0, compute the field subspace M_d of polynomials of degree <N:
```
M_d = sum over tested S of (P/P_S) * k[X]_(<= N_S-d-2).
```
Row-reduce its coefficient vectors in descending degree order. For each ell=0,...,N-1 let b_ell be the first d for which N-1-ell is **not** a pivot degree of M_d. The Smith orders measuring the full polynomial chart inside the charts passing all the tests are exactly
```
w*(ell-b_ell),   ell=0,...,N-1,
```
with zeros discarded and the resulting multiset sorted. In particular the only residue arithmetic needed is the leading-degree flag of the marked cofactor spaces. Different subset choices enter through which cofactors are supplied; no generic-rank hypothesis is imposed.

## Proof

Normalize the physical jth jet by multiplying it by pi^(jw). A physical degree-ell polynomial column becomes pi^(ell w) times the constant column at the u_i. Thus the global lattice consists exactly of formal coefficient vectors whose pi^m digit belongs to G_floor(m/w), where G_d is the field jet image of polynomials of degree at most d. This applies in each tested subset too. Covering all nodes ensures that a vector passing all normalized tests comes from actual physical jet coordinates: on each coordinate j, the modules being tested have digits zero below jw.

Let Q_d be the space of field jets whose restriction to every S lies in its local field image of degree <=d. The lattice of jets passing every test has coefficient digits in Q_floor(m/w). Identify the normalized field jet algebra with k[X]/P, paired by the top coefficient of a product; it is perfect by the [residue pairing calculation](harmonic_hermite_jet_conductor_residue_self_duality_20261210.md). The orthogonal of G_d consists of polynomials of degree <=N-d-2, by degree and dimension. In a subset S the corresponding orthogonal consists of polynomials of degree <=N_S-d-2. The adjoint of restriction carries a local polynomial h to (P/P_S)h: the coefficient-at-infinity identity follows by dividing by P, which cancels the cofactor and leaves the matching residue pairing over P_S. Thus Q_d=M_d^perp.

For any ell, the increment in dimension of G_ell intersect Q_d over G_(ell-1) intersect Q_d is either zero or one. It is one exactly when M_d has no leading-degree pivot at N-1-ell: indeed
```
dim(G_ell intersect Q_d)
  = ell+1 - dim M_d + dim(M_d intersect k[X]_(<=N-ell-2)).
```
The increment stays one once it appears, since Q_d increases with d. Choose a vector of degree ell in Q_(b_ell); these vectors form a common basis for the two flags. To check this, in each Q_d they have precisely one vector for every one-dimensional increment of its intersection with the degree flag, and span by that flag. In the corresponding O-basis the passing lattice is generated with scale pi^(w b_ell), and the global lattice with scale pi^(w ell). Their relative Smith orders are exactly the differences asserted.

As a check, with simple values and all k-element subsets, the degree-d tests for d<k-1 force a global degree-d polynomial, by fixing d+1 anchor values and checking each additional value in a k-subset containing them. At d>=k-1 the local tests are automatic. The decoder gives w,2w,...,(N-k)w. For jets the degree slots need not be consecutive; the premature mode is precisely a missing leading degree in M_d before the individual tests become vacuous.

The algorithm is deliberately constant-chart: deeper changing coefficients require a valuation-ring version rather than substituting this field test at every precision. It separates the exact finite multiway problem from the open global descent question.
