# Full iterated Frobenius profile on the minimum bad-prime Artin family

Extends [Euler's at least p filtration types](https://github.com/eliottcassidy2000/math/commit/814bbc56afd2033ef6d082adb9ebdeabd5c32519) and [Shannon's q-Frobenius rank-three standard-type criterion](https://github.com/eliottcassidy2000/math/commit/249c8c7dee835da628019d076758f52a793f9554). Set q=p^r, r>=1, over a perfect field of characteristic p. Work in the minimum-length q-by-q family, in normal form
    t^q = u^q(c+A(t)+B(u)), c!=0,
    t u^(q+1)=0, t^(q+1)u=0.
Here A has powers 1,...,q−1, B powers 1,...,q (socle coefficient allowed). This is the mixed border family: one solves the original last-row relation by its unit 1-uP(u), noting the cross terms vanish. Its basis is the pure u powers through 2q and t^i u^j for 1<=i<q,0<=j<=q. Normal form substitutions never decrease total degree, so the maximal-ideal filtration is exactly the basis degree filtration.

For h=p^s dividing q (0<=s<=r), let k=q/h. In each of A,B, let ell_A,ell_B be the smallest exponent with nonzero coefficient not divisible by h, or infinity if none. Set d_A=k-floor(ell_A/h) if finite and 0 otherwise; similarly d_B. Then the exact h-Frobenius image dimension is

    k²+2k+d_A+d_B-[ell_A and ell_B both finite].

For h=q this is 3 or 4 precisely as in Shannon's criterion. For h=1 it is q²+2q as required. For h>=pq, the Frobenius image is just the constants when p>2; for p=2 at h=2q it has dimension 2 (constant and socle), and the next iterate is constant. All statements concern the k-linear image, which equals the actual image over a perfect field.

## Proof and the filtration

The baseline span consists of all basis monomials with both exponents divisible by h: 2k+1 pure u slots and (k−1)(k+1) other slots. These are directly h-th powers, hence dimension k²+2k. Quotient by the baseline, leaving only the border positions with exponents not divisible by h. Denote the projections of A,B onto those nonmultiple positions by A*,B*.

Every further h-th power arises from a monomial whose t exponent is at least q. At exponent q and u exponent 0 the extra vector is the joint pair (A*,B*) on the two borders. At t exponent q+ih with i>=1 and u exponent 0, its remainder after subtracting the baseline is the t-border vector t^(ih)A*, truncated at t^q (the t^q term is baseline socle, larger exponents vanish). At t exponent q and u exponent jh with j>=1 the remainder is the u-border vector u^(jh)B*, likewise truncated. Monomials with t>q and u>0 are zero by the defining relations; t^(2q) is a scalar socle element, higher powers vanish. No other missing coordinates can occur.

On each nonempty border there are d_A-1, respectively d_B-1, nonzero positive shifts; they are independent by distinct first exponents. The unshifted pair is independent of both shifted families because it has a strictly earlier first exponent on any nonempty border. Summing gives the formula. The claim about larger h follows from the exact nilpotence height 2q+1 and, for h=2q, both pure powers being nonzero scalar multiples of the socle.

The entire maximal-ideal filtration of the Frobenius image is also explicit. Start with the baseline degrees h(i+j) of the indicated monomials. Append q+ell_A+ih for 1<=i<d_A if A* is nonempty, and q+ell_B+jh for 1<=j<d_B if B* is nonempty. If either is nonempty append q+min(ell_A,ell_B). This is the multiset of filtration jumps, with multiplicity. Indeed the reduced extra vectors have distinct first basis positions, except possibly a tie in total degree on different borders, which does not break independence. No cancellation can raise the degree of a nontrivial combination beyond its lowest pivot degree. Subtracting baseline coordinates first is legitimate since those monomials belong to the image.

Thus for q=p^r the first bad-prime read is a multiscale residue test on the two border polynomials, not merely their first total degree. It is intrinsic to the unmarked ring (the Frobenius image and maximal-ideal filtration are preserved by isomorphism), but is not claimed to be a complete classification of wild types.
