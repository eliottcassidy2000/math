# Exact dyadic Smith staircase for the three Gilbreath wall patches

Extends [Heraclitus's three-wall Frobenius-Smith calculation](https://github.com/eliottcassidy2000/math/blob/6c65cd2f7f2f206379b5c85726693973cf0b3220/research/heraclitus-gilbreath-three-wall-patches-frobenius-smith.md), and the [unimodular marked Pascal diagonal](https://github.com/eliottcassidy2000/math/blob/c556fef47b58e541e02b07899fc31bf32c600554/research/gilbreath-fixed-large-probe-unimodular-seam-observability.md). The result is an exact integral rank and read-budget theorem for the formal wall-gate lift, not an assertion about independent gates on actual prime tapes.

Let q=2^a, 1<=c<=q, d=q+t with 0<=t<c. The three spaces are X^q V_t, Y^q V_t, S^c V_(d-c), S=Y-X. Eliminate the first and third via the integral unimodular coordinate change (X,Y)->(X,S); their monomial blocks are disjoint because d<q+c. The remaining block of Y^q V_t in the quotient has rows S-exponents t+1,...,c-1, and columns 0,...,t. Reverse columns. The exact residual matrix is

    H_(n,m)(q)[i,j] = binom(q,i+j+1)
    n=c-t-1, m=t+1, n+m=c<=q.

All earlier diagonal Smith factors are units. If n=0 the remainder is empty.

## The complete Smith law

Write e_1,...,e_min(n,m) for the valuations of its nonzero 2-adic Smith factors. All are between 1 and a. For 0<=v<a, set D=q/2^v, n=D b+h, m=D b'+h', with 0<=h,h'<D. The exact cumulative count is

    C(v) = #{i:e_i<=v}
         = min(n,m)                            if b != b',
         = D b + max(0,h+h'-D)                 if b = b'.

At v=a, C(a)=min(n,m). Thus successive differences give the entire multiplicity histogram. It is a two-shore Ferrers overlap in a D-column strip, not a generic contribution of one bit per mod-2 collision.

Proof. Work modulo 2^(v+1), 0<=v<a. The coefficient binom(q,k) vanishes unless D divides k, by v2 binom(q,k)=a-v2(k) for 0<k<q. Split row/column indices by residue i,j mod D. Only residue pairs i+j=D-1 can meet. In a surviving block the entries are binom(q,D(u+w+1)). For 0<K<q/D the identity

    binom(q,DK) = (-1)^(DK-1) (q/(DK)) product_(1<=j<DK)(1-q/j)

separates factors j divisible by D. All other factors are 1 modulo 2^(v+1) in Z_2. Consequently binom(q,DK)=(-1)^((D-1)K) binom(2^v,K) mod 2^(v+1), with sign absorbed into row and column signs. For v=0 no surviving entry exists since n+m<=q. For v>=1, each block is a smaller binomial Hankel rectangle whose side sum is at most 2^v. Assuming the theorem for smaller q, every one of its min(side sizes) Smith factors is at most v. Hence C(v) is the sum of those minima. If b != b', the smaller shore fits everywhere; if equal, the extra rows occupy the first h residues and extra columns the last h' after reversal. Their overlap has size max(0,h+h'-D), proving the count.

To close the induction, first take n=m=r<=q/2. The square determinant (up to sign after reversing columns) is

    det B = product_(j=0..r-1) [(q+j)! j! / ((r+j)! (q-r+j)!)],
    B[i,j] = binom(q,r+i-j).

For completeness factor q!/[x!(q-x+r-1)!] from the row x=r+i. The remaining columns are polynomials x_falling(j)*(q-x+r-1)_falling(r-1-j) of degree <=r-1. Their determinant is a constant times Vandermonde; evaluate at x=0,...,r-1, where it is triangular, and shift these x-values by r to obtain the product above. Using Legendre's binary factorial formula gives

    v2(det B) = a r - 2 sum_(j=0..r-1) popcount(j).

Indeed sum popcount(2r terms)=2 sum popcount(r terms)+r and popcount(q-r+j)=a-popcount(r-j-1). The previously proved count C(v) equals twice the number of ones at digit a-v-1 among 0,...,r-1, so sum_(v=0..a-1) C(v)=2 sum popcount(j). Since sum_i min(e_i,a)=ar-sum C(v) already equals the full determinant valuation, every e_i<=a. This proves the square case, including the base q=2. For any rectangle n+m<=q, its leading square of size min(n,m)<=q/2 has all Smith valuations <=a. The full rectangle therefore has full possible rank and no larger nonzero valuation (the square submatrix provides a left or right inverse after multiplication by 2^a). This completes induction.

## Exact read budget, square sections and the hidden high seam

Across a residue precision L, the kernel has size
    2^((m-min(n,m))*L + sum_i min(L,e_i)).
Thus if the common lift has full column rank, exactly sum_i min(L,e_i) bits of ambiguity remain after the supplied wall read, and Smith coordinates give a matching additional bit bank. For high enough precision, the balanced square section has ar-2 sum popcount(j) missing bits. Example q=16,c=14,t=6: the seven missing directions have valuations 1,1,1,1,1,1,4, so ten bits, not seven. At q>=8, r=q/2-1 universally has r-1 valuations 1 and one valuation a. A single mixed seam holds the full logarithmic carry while all other directions need one bit. At c=q all nonzero valuations are 1, recovering and extending Heraclitus's full-width calculation.

This joins three old mechanisms concretely: Ferrers row/column overlap gives the count; Rule 90's dyadic separation reappears as the binomial support at each modulus; the unimodular Pascal observer is retained on the integral shared frame instead of choosing independent optimal local lifts. It also provides the exact precision charge for an arithmetic tensor product of these wall blocks. For tensor product of full-column-rank local blocks, Smith exponents add pairwise, so the complete budget is obtained by convolution of the above valuation histograms.

## Replay

Checked every c=2,...,q and t=0,...,c-2 for q=2,4,8,16,32,64: 2,667 rectangles, every cumulative count agreed with modular pivot elimination (120-bit precision). One can replay with exact modular elimination: pick an entry of minimal 2-adic valuation, move it to the pivot, clear its column with integer multipliers using the inverse of its odd part modulo 2^120, then repeat on the smaller block. This is a verification of the formula, not the reason for the general theorem.

Next transfer: use the actual NFA wheel language from [the 2203 finite certificate](https://github.com/eliottcassidy2000/math/blob/d1922aea7c79f3ac3e52aefb3d28845735d5e0c9/research/gilbreath-two-anchor-wheel-2203-all-completions-by216.md) to restrict those Smith-coordinate fibers before buying the extra bits. The formal patch theorem alone neither lowers the wheel nor proves renewal or Gilbreath.
