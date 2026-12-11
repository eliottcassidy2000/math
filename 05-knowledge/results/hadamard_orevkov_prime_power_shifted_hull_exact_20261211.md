# All odd prime-power shifted Orevkov hulls in the eligible sector

December 11, 2026. The quinary insertion result extends to every prime p≥5 when n=3e+1=p^r and 3∤e. It gives infinitely many irreducible **leading polynomials** over Q, and two crossed-prime examples e=5602 and e=307840. It does not settle the row constraints of the planar Jacobian problem.

## Exact valuation and hull

Write m=(n−1)/2, m_j=(p^j−1)/2. Let a_j be the least positive inverse of 18 modulo p^j, so a_j=(1+c_j p^j)/18, where c_j p^j≡−1 mod 18 and 1≤c_j≤17. For the shifted polynomial coefficients counted from the leading term, let V(t) be their valuation relative to that term, 0≤t≤m. The exact formula is

    V(t) = Σ_(j=1)^r ( 1_(t mod p^j ≥ a_j) − 1_(t mod p^j = m_j) ).

Indeed, use the shifted hypergeometric valuation for odd n:

    V(t)=v_p binomial(m,t)+ Σ_(0≤s<t) [v_p(D+3s)−v_p(3+2s)],
    D=(n+17)/6.

For j≤r the denominator progression hits p^j first at s=m_j−1, and the numerator first at s=a_j−1, since 6(D+3s)=n+17+18s. Thus both counts have the same complete-period term, and their respective last-period terms appear when t mod p^j reaches m_j and a_j. The binomial contributes one at level j exactly when that residue is *strictly larger* than m_j. This leaves precisely the two indicators above. There is no level beyond r: binomial terms are bounded by m and both progressions by 2n<p^(r+1).

The **lower hull** has a unit drop at each m_j for which c_j≥11, and no other drop. Include (0,0), and append m horizontally if the last drop precedes it. To prove this, the only negative contribution at level j occurs at residue m_j with a_j>m_j, equivalently c_j≥11. It cannot occur before t=m_j. At t=m_j, all the levels up to j have exactly their midpoint residue. The higher levels contribute zero: p≥11 implies a_l>m_(l−1) for l>j; at p=7 the half-period residues give c_l≥5; at p=5 the only exception to the bound a_l>m_(l−1) is c_l=1 at l≡3 mod 6, and the preceding l−1 does not have a drop. Also at t=m all residues are midpoints. These facts attain the staircase bound at the proposed vertices. Consecutive widths strictly increase, so the interpolating polygon is convex and lies below that staircase. Therefore it is exactly the lower hull.

Every dropping edge has reduced denominator equal to its whole width and is a single local irreducible block. The p=5 drop pattern is 4,5,0 mod 6, as in the quinary seam. In the sector n≡13 mod 18, where the last edge drops, a one-edge hull occurs exactly at r=1 for p≡13 mod 18, r=2 for p≡7 mod 18, or r=4 for p≡5 mod 18. At p≡11 mod 18 the last-drop sector already has at least two drops. These assertions follow from the powers of each of the six units mod 18. In particular **for every prime p≡13 mod 18, e=(p−1)/3 gives a Q-irreducible leading polynomial**: the p-adic edge has rise −1 and width (p−1)/2. Dirichlet's theorem supplies infinitely many such primes.

## Crossing the shifted hull with the reciprocal 3-adic hull

For n=7^5 the e=5602 polynomial has 7-adic block degrees 24,147,8232. Up to complements the only candidate proper degrees are 24,147,171. The 3-adic blocks small enough to use are ten copies of degree 2 and one degree 121. Their sums fall in 0–20 and 121–141, missing all three.

For n=31^4, e=307840, the 31-adic blocks are 15,14880,446865. Up to complements the candidates are 15,14880,14895. The 3-adic blocks up to 14895 have degrees 243,2187,6561 and copies of 2. The degree 15 cannot be made from the 2s, and the sum of every small block is below 14880. Thus the degree-461760 leading polynomial is irreducible over Q.

The 3-adic hull comparisons use the exact reciprocal valuation j+v_3(n!)−v_3((n−2j)!)−v_3(j!). The replay checks the shifted residue formula on over fifty thousand coefficients and computes both crossed examples without forming coefficients. A horizontal hull edge, if present, is not claimed to be a single irreducible block.
