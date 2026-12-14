# An arc can avoid one forbidden symbol in every coordinate, with an exact parity extremum

The [full-support escape](https://github.com/eliottcassidy2000/math/blob/7e2a899177966d535e9699712247617d224e29ab/research/grassmann_arc_gate_no_higher_rank_odd_field_exceptions_20261214.md) avoids zero on every coordinate of a rank-k arc. The same construction avoids **any prescribed forbidden word**, one symbol per coordinate. Moreover there is an exact formula for how affine offsets change the number of escapes: for even k, the original linear test is the worst case and for odd k it is the best case, with equality only when the forbidden word itself is a codeword (assuming m>k).

Let the m columns of a k-by-m matrix over F_q have every k columns independent, with m>k. Given b in F_q^m, count A(b)=#{x in F_q^k : (xG)_i≠b_i for every coordinate i}.

## Constructive escape in every coset

If q>2 and k≥3, A(b)>0 for every b. Put the first k columns in systematic form and translate each message coordinate by its forbidden symbol, so its allowed choices are exactly the nonzero field elements. Each extra column has all nonzero coefficients. As in the cited proof its slopes in any pair of message coordinates are distinct and nonzero, so there are at most q−1 extra columns.

Pick one extra column, and make its forbidden root in the last variable equal to zero. This requires prescribing the weighted sum of the first k−1 translated coordinates. Every element of F_q is a sum of two nonzero elements: choose the first outside {0,target}, and use the complement. Fixing any remaining nonzero coordinates and scaling by their nonzero coefficients therefore supplies the requested prefix. The last variable retains q−1 nonzero values, and at most q−2 are blocked by the other columns. This proves the stronger escape even for an adversarial affine word. In coding terms, every coset of this linear code contains a word of full support.

## An exact affine census and the parity rule

For each x put j_x=#{i:(xG)_i=b_i}. Every set of h≤k coordinate equalities has exactly q^(k−h) solutions. Truncated inclusion–exclusion therefore gives

    A(b) = Σ_(h=0)^(k−1) (−1)^h binom(m,h) q^(k−h)
             + (−1)^k Σ_(x:j_x≥k) binom(j_x−1,k−1).

Indeed the truncated sum at a point with j≥k satisfied equalities is (−1)^(k−1) binom(j−1,k−1), and at a point with 0<j<k it is zero. Now count the k-subsets of equalities by their unique intersection point, obtaining Σ_x binom(j_x,k)=binom(m,k). Since binom(j−1,k−1)=(k/j)binom(j,k),

    binom(m−1,k−1) ≤ Σ_(x:j_x≥k) binom(j_x−1,k−1) ≤ binom(m,k).

The lower equality holds precisely when every point with j_x≥k has j_x=m; equivalently all m affine hyperplanes meet at one point, or b belongs to the code. The upper equality holds precisely when no point lies in more than k of the hyperplanes. This proves the claimed even/odd reversal. It uses the entire joint collision distribution, not just the number of forbidden symbols or pair intersections.

In particular for k=2 and m=q+1 the concurrent arrangement has zero escapes (one forbidden line in every direction through the same point), but every forbidden word outside the code has a positive number of escapes by strictness. Thus the exceptional projective-line blocking phenomenon is exactly an affine concurrency condition, and is destroyed by any inconsistent offset. This calculation is about finite framed reads, not a cross-prime construction.
