# Sharp Collatz swap-cube cost with a common backward word

[Shannon's join cubes](https://github.com/eliottcassidy2000/math/commit/c7b590f155d03b51bb3c91250d7a6e3e3a3738bd) allow each start to have an odd predecessor with an independently selected exponent. The [internal-seam collar](https://github.com/eliottcassidy2000/math/commit/6fb0597d8943fbf6e8cd0a696b17c52b8698b79e) lets us instead keep one shared backward *word*, not just one yes/no answer per root.

Fix J≥0 and prescribe any word of J positive backward halving exponents. Among signed join cubes with r independent disjoint adjacent swaps and endpoints as in Shannon's model, asking every one of the 2^r starts to admit this same backward exponent word has the exact minimum forward halving budget

    H_min(r,J)=2r + 3^(J+1)(9^r-1)/4.

The common word means the predecessor exponents agree; it does not mean the distinct starts share an earlier odd vertex. At r=2 and J=1 this costs **184** forward halvings, using pairs (1,19) and (1,163). This differs from the already proved minimum 76 when each of four starts may choose its own first predecessor exponent. The formula holds on either signed rail and concerns this independent swap class only.

## The exact common-residue test

Let a chosen backward word have total exponent B and affine numerator C_b, so a candidate predecessor is (2^B x-C_b)/3^J. It is integral iff x≡2^(-B) C_b mod 3^J. Given a large positive x in this class, its oddness, intermediate integrality and correct positive valuation sequence follow by peeling the word backward. Thus the same word for every start requires all starts in a *single specified* residue class mod 3^J.

For the all-forward cube, change one cumulative mark at position i by exchanging adjacent unequal valuations a,b. The start difference is, up to sign, 2^P(2^b-2^a)/3^(i+1), where P is the total before that pair. So every switch must have 2^b-2^a divisible by 3^(i+1+J). This holds exactly when the nonzero difference b-a is a multiple of 2·3^(i+J), by the order of 2 mod 3^(i+1+J). Because switches are disjoint and each preserves its two-step total, their effects on the initial starts are independent additive increments. Therefore the separate conditions also suffice for every corner to land in the same class.

If the switches are at positions i_1<...<i_r with no shared slots, i_j≥2j-1. The least forward cost is obtained with minimal positions and smaller exponent 1 in every pair, giving at least 2+2·3^(2j-1+J) per pair. The geometric sum is H_min above. To attain it, choose the common odd terminal y in the progression modulo 3^k from the join condition. Varying it in this progression varies the base start by a unit times an arbitrary residue mod 3^J (and imposing odd y does not change that). Hence a terminal class can be chosen giving the specific required backward word. Take y sufficiently large for positivity and outside the finitely many exceptional coincidences of distinct affine middle histories, as in Shannon's construction.

This is the exact distinction between *one global lift with a named rule* and a family of independently cheapest local lifts. Here every additional ternary digit multiplies the excess halving budget by three, but only when the word itself has to be common. The user's inverse-tree tournament analogy keeps that choice visible instead of conflating the two constraints.
