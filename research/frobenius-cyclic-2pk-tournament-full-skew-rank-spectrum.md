# Cyclic antipodally tied packets on 2 p^k sheets

Extend the [twice-prime-square spectrum](https://github.com/eliottcassidy2000/math/blob/d3fd0986f1527fe7d592ab916a6492d272c4b4f8/research/riemann-frobenius-tournament-twice-prime-square-skew-ranks.md) to every odd prime p and k>=1. Split the two characters on C_2 to obtain skew rows A,B on C_(p^k), exactly one taking value ±1 at every nonzero difference. The sum of the row ranks is the packet rank.

For p>=5 the exact spectrum is

    p^k - 1 + sum over j in S of phi(p^j), for every S⊂{1,...,k}.

For p=3, precisely **S={1}** is impossible; every other subset occurs. Here S is the set of Fourier orders that occur in both rows. Thus the missing rank 10 at 18 sheets persists as the single missing subset (and rank) at every ternary power. For example 54 sheets have ranks 26,32,34,44,46,50,52, but not 28.

## Pure-order cylinders

At least one row contributes for every nontrivial order: A+B is an odd cyclic tournament row, which cannot vanish at an odd-order root other than 1, by reduction modulo 2. Rational rows contribute either all or none of a given cyclotomic order. As usual a function on residues modulo p^j whose sums over every fiber mod p^(j-1) are zero has pure Fourier order p^j, when periodically extended. In particular the antisymmetric pair of cylinders at ±u p^(j-1) modulo p^j has pure order j. Different j use disjoint valuation shells.

For p>=5, put the cylinder pair u=1 into B at each desired order j, and nothing else in B. Put the complement in A. In A choose signs +1 on the cylinder u=2 and -1 on its opposite at every j (all other signs may be arbitrary). The aggregates of A on those two cylinders are distinct in the same parent fiber modulo p^(j-1): therefore A has order j, regardless of all the other signs. This realizes every subset independently.

## Ternary existence except the singleton

Now p=3, so a shell is exactly the pure cylinder pair u=1.

If 1 is not desired, put each desired whole shell into B. Put each other whole shell into A with the pure-order signs. In the unit shell of A, flip the signs at one selected pair of opposite sites at the finest precision. For every desired j>=2, the original A sum had zero there and this flip has a nonzero contribution: its Fourier value is a nonzero multiple of ζ^u−ζ^(−u), for a unit u. At all other orders at least one row already has a contribution. Thus the requested duplication is attained, including the empty subset.

If 1 and some higher order are desired, let h be the largest desired order. In the unit shell, work first modulo 3^h, and extend periodically to the original size. For every parent class congruent to +1 modulo 3, viewed modulo 3^(h−1), put exactly one of its three children into B with positive sign; give the two other children to A with positive sign. Reflect antisymmetrically in the -1 class. In B this unit contribution has exactly orders 1 and h: the parent aggregates are uniform, but the children differ. In A it also has 1 and h. Put all other desired shells j>=2 wholly in B; put the rest in A, with their pure-order signs. If h>2, flip one opposite pair of A's selected unit positions modulo 3^h. This introduces every intermediate desired order in A: before the flip A had zero at those desired intermediate orders, since their whole shells were assigned to B. It cannot remove order 1, since there were 2*3^(h−2)>2 positive slots in the +1 class before the flip; and order h remains in A on an untouched parent fiber. If h=2 no intermediate orders need adding, so use no flip. B's duplicated orders are exactly the requested ones; when h's pure shell is added to B, its child witness in a unit parent is untouched.

## Why duplication at order 3 alone is impossible

Allow the slightly more general invariant that the two skew rows have complementary support, and every nonzero coefficient is an odd integer (not necessarily ±1). If only one row has the top order, the other is constant on fibers of reduction by one power of 3: its polynomial is a multiple of the top cyclotomic polynomial, whose coefficients form the fiber sums. Hence in each nonzero residue fiber either this periodic row fills every site with the same odd coefficient, or the other row fills every site with odd coefficients. Sum over fibers. Each nonzero residue remains assigned to exactly one row, with an odd and therefore nonzero aggregate, because the fiber has odd size. At the zero residue the aggregate of each row is zero by skew symmetry. The Fourier data at all lower orders are exactly those of these aggregate rows.

If no order above j=1 is duplicated, there is always at least one contributing row (their sum still reduces to the all-ones off-diagonal tournament row modulo 2). Therefore repeat the descent down to three sites. The single opposite difference pair there cannot give both rows nonzero, contradicting duplication at j=1. Distinct subsets give distinct ranks because phi(p^j)=(p-1)p^(j-1).

This is a rank classification of finite cyclic comparison graphs. It does not assert anything about the integral repair or realization of their Frobenius sheets.
