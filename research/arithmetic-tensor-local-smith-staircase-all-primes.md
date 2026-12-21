# Prime-power local Smith staircase: arbitrary integer binomial height

The [dyadic three-wall theorem](https://github.com/eliottcassidy2000/math/blob/1efb8adb365729b234e687d3a865ca00949e4154/research/gilbreath-three-wall-dyadic-smith-staircase-all-widths.md) has an arithmetic extension to every prime, and does not actually require the binomial height itself to be a prime power.

Let Q be a positive integer, p prime, a=v_p(Q)>=1, P=p^a. Take positive n,m with n+m<=P. For H[i,j]=binom(Q,i+j+1), the complete p-adic Smith law is independent of the unit Q/P. For 0<=v<a, put D=P/p^v and n=Db+h, m=Db'+h'. Then the count of nonzero Smith exponents <=v is

    C(v)=min(n,m) if b != b',
    C(v)=Db+max(0,h+h'-D) otherwise.

All min(n,m) exponents are <=a. In particular every local block of height Q whose two shores fit within the p-primary part of Q has the same marked precision budget as the corresponding prime-power height. If Q itself is a power of p, this covers every possible three-wall strip at that height.

Proof. For 0<k<P,
    binom(Q,k)=(-1)^(k-1)(Q/k) product_(j=1..k-1)(1-Q/j)
has v_p=a-v_p(k), because every factor in the product is a p-adic unit. Mod p^(v+1), the matrix splits into residue pairs i+j=-1 mod D. For each paired block,
    binom(Q,DK)=(-1)^((D-1)K)binom(Q/D,K) mod p^(v+1)
by retaining the j divisible by D; all removed factors are 1 modulo p^(v+1). Absorb signs as before. The new shore sum is <=p^v: for a surviving block, its largest index D(U+W+1) is <=n+m-1<P, hence U+W+1<p^v. Induction on a applies to Q/D and gives exactly min of the new shore sizes at precision v+1. Their sum is the above overlap count. At v=0 there are no possible pairs with positive sizes.

To prove all square exponents <=a, use the same factorial determinant for n=m=r. Legendre's formula at moduli D=p,p^2,...,P gives the contribution
    sum_(j=0..r-1) (2 floor(j/D)-floor((r+j)/D)-floor((j-r)/D))
    = min(r mod D,D-r mod D)
    = r-C(log_p(P/D)).
Indeed writing j=Dk+s, r=Db+h, the summand is 1[s<h]-1[s>=D-h]; complete residue blocks cancel and the remaining h residues give the stated count. Larger powers D>P contribute zero: Q mod D is a nonzero multiple of P and both Q+j and Q-r+j stay inside that same D-cell, while r+j<D. Therefore the full determinant valuation is ar-sum_(v=0..a-1) C(v), exactly equal to the sum of the truncated exponents min(e_i,a). No exponent larger than a is possible. A leading square of side min(n,m) bounds the rectangle, as in the dyadic proof. This closes the induction for arbitrary Q.

Example: n=m=(P-1)/2 for odd p. For every v<a, D odd, r mod D=(D-1)/2 and
    C(v)=(P-D)/2.
There are (p-1)p^(a-v)/2 exponents equal to v for 1<=v<=a (the v=1 formula and successive differences agree). Hence in the balanced maximally wide odd-prime section the highest exponent a has multiplicity (p-1)/2, rather than the sole dyadic outlier at r=P/2-1. The total valuation is half of sum_(k=1..a)(p^k-1), a genuine p-ary geometric budget.

More precisely the total is sum_(v=0..a-1)(D-1)/2 = (p^(a+1)-p)/(2(p-1))-a/2.

The dyadic, ternary and higher-prime frames thus have a common integral definition, with a different multiplicity of the deepest carry. The valuation profile under tensor products of full-rank local blocks is a convolution, since diagonal Smith bases tensor to diagonal forms. Across different p, do not multiply the local matrices or choose independent rational lifts; the theorem specifies a local comparison budget only. A global marked lift is still needed for absolute shtuka, and the prime adjacency constraint remains needed for Gilbreath.

Checked 2,030 rectangles at p=3,5,7,11,13, up to P=49 (unit Q/P=1), all with exact modular elimination. Formula and proof apply to arbitrary unit.
