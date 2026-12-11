# Every fixed low Paley Smith level is eventually a Hamming sphere

In the [Paley conference rank classification](https://github.com/eliottcassidy2000/math/blob/758e9e175083b5ff50fedc4eb16fe7390b1f9e34/05-knowledge/results/gauss_paley_two_dimensional_quotient_smith_spectrum_classification_20261211.md), set d=(p−1)/2 for p≡3 mod 4. A conference sign vector has rank s(d+2−s), where s is its least binary apolar degree. The [exact first two frequencies](https://github.com/eliottcassidy2000/math/blob/main/05-knowledge/results/kaczynski_paley_conference_first_two_smith_profile_frequencies_20261211.md) describe the first two Hamming shells around signed conference columns.

**Theorem.** For every s>=1 and every p>256 s² 4^s, the level s consists exactly of the conference columns with arbitrary sign at their zero entry and s−1 flips at other entries (either overall column sign). Its exact count is

    4(p+1) binomial(p,s−1).

Thus the Hamming description holds for every fixed degree at sufficiently large primes, and uniformly for s below about (log_2 p)/2 with logarithmic slack. The displayed cutoff is only sufficient. There can be genuine extra profiles at small primes. The p=11 exact count at s=3 is 3,520, of which 880 are outside the two-flip shell; at p=19 every one of the 13,680 level-3 profiles is already in the two-flip shell. These are sign-vector counts, not unlabelled isomorphism counts or an every-profile extension-degree threshold.

## Setup and the repeated/nonrational obstruction

Use the projective conference matrix C_ij=chi(det(r_i,r_j)), C^T C=pI, sign vector epsilon, and t=C^T epsilon. Its entries are odd, |t_j|<=p, and sum t_j²=p(p+1). The reduced form is F(z)=sum_i epsilon_i det(r_i,z)^d. At a ray it gives the residue of t, up to the quadratic sign of the chosen representative. A nonzero residue has a unique odd lift in [−p,p]. At residue zero the two possible lifts are ±p, of the same magnitude.

Factor a least apolar operator of degree s over the algebraic closure, with root multiplicities m_i at r distinct rays, sum m_i=s. Choose a rational affine chart avoiding every root at infinity. Its corresponding primal linear forms may be written L_i(X,Y)=Y−rho_i X. The exact confluent-power expansion is

    F(X,Y)=sum_i sum_(0<=j<m_i) c_(i,j) X^j L_i^(d−j),
    c_(i,m_i−1) != 0.

Indeed the m_i directional derivatives tangent to L_i kill the indicated terms; in the degree-d perfect pairing, these columns are the first m_i evaluation jets at the corresponding points. They are independent by univariate Hermite interpolation. The operator of order s has kernel dimension s, by dualizing multiplication by that operator; hence the jets span the kernel. If the last coefficient on a ray vanished, removing one copy of that differential factor would still annihilate F, contrary to minimality.

For a finite rational parameter x avoiding the roots, (x−rho_i)^d is a choice of square root of (x−rho_i^p)/(x−rho_i). Thus the evaluation of F is among the values of the algebraic function

    sum_i Z_i(x) R_i(x),
    Z_i²=(x−rho_i^p)/(x−rho_i),
    R_i=sum_(j<m_i) c_(i,j)/(x−rho_i)^j.

If some root is nonrational or repeated, at that rho_i the corresponding term has a pole (half-integral order for a nonrational root), and no other term has a pole there. Every signed branch is consequently nonconstant. For any target y, multiply y−sum_i sigma_i Z_i R_i over all 2^r sign choices sigma. This is a nonzero rational function: the formal product uses only even powers of each Z_i, and each factor is nonzero by the pole. At infinity it is bounded. Its total pole order is at most 2^r sum_i m_i <= B, where B=2^s s. Hence the value y can occur at no more than B finite rational parameter values outside the roots. The proof does not require the square-root extensions to be independent.

For each odd magnitude the two possible residues cost at most 2B positions among those rays. Take M=floor(p/(8B)). At most p/4 rays there have magnitude <=2M−1, and we dropped at most r finite parameters. At least p/2 rays therefore have magnitude >=p/(8B) when p>256 B². Their energy alone exceeds p(p+1). This contradiction rules out every repeated or nonsplit least apolar operator in the stated range.

## Split roots force physical sign flips

Assume now that the s roots are rational and simple. Use their actual conference linear forms, with coefficients w_i mod p, and normalize affine representatives by the first form equal to 1. The other s−1 forms are distinct affine factors up to scaling. By [Weil's character-sum bound](https://doi.org/10.1073/pnas.34.5.204), each relative sign pattern occurs on at least p/2^s rays in the stated range. To check the margin, expand its indicator, omit at most s−1 roots and bound each nontrivial correlation by at most s sqrt(p). The large-prime inequality leaves more than half the empty-term contribution.

Each of the odd lifts for these sign patterns has absolute value at most R=sqrt(2^s(p+1)) by the total energy. Compare the all-plus pattern to the pattern changing just sign i, for every i>1. Half their difference gives an *integer* representative of w_i bounded by R, because the two compared lifts are odd and their difference is even. Choose w_1 by subtracting the sum of the other representatives from the all-plus lift. Their total absolute value is then at most (2s−1)R<p/4. Their sum is odd.

At a distinguished support ray j, the integer raw weight (C^T w)_j omits w_j and hence is even iff w_j is odd. All raw weights are smaller than p/4 in magnitude. Thus each odd w_j would require a repaired t_j with magnitude >3p/4. There is exactly one odd coefficient: at least one by parity, and two would violate the energy. Away from its ray, all raw weights are already the required odd lifts. For the sole odd ray j, write the repair as plus or minus p:

    t = C^T w + eta p e_j,    epsilon = w + eta C e_j,    eta in {−1,1}.

At j this forces w_j=epsilon_j=±1. At each other support ray, w_i=epsilon_i−eta C_ij is nonzero and therefore ±2: it flips exactly that signed column entry. The converse for any s−1 distinct flips is the projective Vandermonde construction in the rank classification. The anchor is unique here because its weight has magnitude p−2(s−1) and all others have magnitude at most 2(s−1)+1. The free anchor sign, global column sign, choice of anchor, and set of flips give the stated count. For fixed p these sign-vector frequencies transfer in the large odd extension limit by the same character-sum equidistribution as for the first two profiles.

For the finite checks reported above, the divided-power coefficients g_i of F give the (d−2)-by-4 cubic Hankel matrix (g_(i+j)). An exact Gray sweep of half the sign cube (the other half is simultaneous reversal) updates both the g_i and t_i. Rank below 4 gives degree <=3; discard levels 1 and 2 using max |t_i|=p or p−2, respectively. The distance to the nearest signed completed column is (p−max|t_i|)/2, since only its p nonzero signs can disagree and its zero-coordinate sign is free.


## The small-prime exception at 11 is precisely an irreducible-cubic packet

At p=11 there are only three levels, since d=5. The first two counts give 2^12−48−528=3,520 at s=3, and the two-flip shell has 4·12·binom(11,2)=2,640 (its anchor has magnitude 7, strictly above the other magnitudes). The remaining 880 in fact form **one pair of opposite signs for each irreducible binary cubic up to scaling**.

Use representatives (1,i) for 0<=i<=10 and (0,1) at infinity. Put minus signs exactly at i=0,2,3. Writing F in divided-power coefficient order with increasing X exponent gives (5,10,7,4,4,10) mod 11. The cubic Hankel kernel has monic dehomogenization z³+10z²+3z+10, with no root over F_11. This seed is not in the two-flip shell, whose least apolar cubics split at the three support rays. The PGL2(F_11) change of variables is a signed permutation on the conference sign cube (a linear form scales on each ray and Euler's criterion supplies each sign). It acts transitively on irreducible cubic root triples: the action on the 11³−11 degree-three elements is free because any nonidentity fractional linear transformation fixing an element gives a quadratic equation, and |PGL2(F_11)|=11³−11. The 440 Frobenius triples therefore all occur, each with at least its two opposite sign vectors. The remaining budget is exactly 880, so there are no others. At p=19 and p=23 the exact sweeps find no extra s=3 profiles, with counts 13,680 and 24,288 respectively.
