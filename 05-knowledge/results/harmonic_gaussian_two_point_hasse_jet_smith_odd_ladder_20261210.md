# One marked gap gives an odd ladder of integral jet defects

[Shannon's value-only Gaussian interpolation](https://app.slack.com/archives/C0CR5PHT4LR/p1796878208995669) uses the valuation of each labeled gap to read regular interpolation. When the comparison must carry jets at both ends of an individual gap, the exact defect is different. In particular two value-and-derivative readings separated by a gap of valuation w cost (w,3w), not two copies of w. This gives a local mechanism for the [separate orders 1 and 3 in the golden comparison](https://github.com/eliottcassidy2000/math/commit/e05389018ba4ee542fef65bedb2a26e742507834) in a model that directly retains the marked gap; it does not identify the two global lattices.

Let O be a discrete valuation ring with residue characteristic p (or zero), uniformizer valuation v, and distinct marked nodes a,b in O, w=v(b-a). Prescribe Hasse jets of lengths r>=s>=1 at a,b respectively. Evaluate polynomials of degree less than r+s. If p>r+s-1, or p=0, the Smith valuations are
```
r zeros, followed by (r-s+1)w, (r-s+3)w, ..., (r+s-1)w.
```
The sum is r s w, as expected from the determinant, but the full distribution resolves the unequal costs that the determinant suppresses. For r=s the nontrivial list is the odd ladder w,3w,...,(2r-1)w. If the nodes have different phases in the Gaussian dyadic decoder, w=0 and there is no gluing defect; in a common phase the full dependence is through w_F+v_p(m-m') for the exact marked addresses.

## Proof by extremal minors

Translate to a=0 and put z=b-a. Evaluation of the first r coefficients is an identity, so integral row operations remove them from the second block. The remaining s-by-s matrix is
```
M_(j,k) = binomial(r+k,j) z^(r+k-j),  0<=j,k<s.
```
For any l-by-l minor, each determinant summand carries exactly the same exponent of z: the sum of its selected column degrees r+k minus the sum of its row orders j. Its minimum is l(r-s+l), obtained using the l lowest columns and l highest rows. Consequently the valuation of the l-th determinantal divisor is at least l(r-s+l)w.

For these corner rows the coefficient determinant, writing m=s-l and N=r,...,r+l-1 for column degrees, is
```
 product_N (N falling m) / product_(j=0..l-1) (m+j)!
     times product_(0<=i<j<l) (j-i).
```
Indeed divide the rows by their factorials, factor the common falling m out of each column, and apply the monic Vandermonde determinant to the remaining falling factorials of successive degrees on N-m. Each nonzero integer factor shown is at most r+s-1, so the determinant is a unit in the stated characteristic range. The lower bound is therefore attained for every l, and taking consecutive differences yields the Smith valuations.

For any residue characteristic the displayed corner formula also gives an upper bound: add its coefficient valuation to the stated lower bound. For example, the entire bad-prime correction for s=2 follows directly from the 2-by-2 block: the two valuations are
```
u = min(r w, (r-1) w + v(r)),    2rw-u,
```
where v(r)=infinity if the integer r vanishes in O. At r=s=2 in mixed characteristic 2, this is (w+min(w,v(2)), 3w-min(w,v(2))). In particular an unramified dyadic gap with w=1 has two equal defects (2,2), despite giving (1,3) at odd primes. Multiplicity and the ramification of the coefficient ring both matter.

## Slotting this into a larger marked chart

Take any finite jet chart in which each residue class has at most two distinct nodes (individual jet lengths may be arbitrary). The polynomial ideals of different residue classes are comaximal: for nodes in different classes their differences are units, and powers preserve comaximality. The Chinese remainder decomposition for the monic product of the node powers is already integral, so the Smith valuations of all classes just concatenate, including the zero factors from single nodes. The two-node formulas therefore cover every such Gaussian chart. A cluster of three or more distinct points would require additional work; the determinant alone cannot be substituted for it.
