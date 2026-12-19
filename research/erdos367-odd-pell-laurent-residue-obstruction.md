# Odd full parts: the missing Pell degree is a Laurent residue obstruction

This asks whether [the remaining odd-r exponent gap](https://github.com/eliottcassidy2000/math/blob/232ea7813ece4c25ebaccac1d43f5c95b3f855eb/research/erdos367-log-gain-on-an-already-full-neighbor.md) could be repaired by keeping the full Pell unit z=x+y sqrt(D), rather than throwing away y and using an ordinary polynomial in x. The short answer is **no for that flat Laurent ansatz**. There is a precise obstruction, and the first allowed bandwidth has an explicit one-parameter family. This is a statement about the ansatz, not an upper bound for #367.

Let r>=3 be odd and let L(z) be a Laurent polynomial in characteristic zero, supported on exponents [-ell,ell]. Require
```
L(-1)=-1, L(1)=1,
ord_(z=-1)(L+1) >= r,    ord_(z=1)(L-1) >= r.
```
These are the natural full-order conditions when using z-1 and z+1 as marked factors rather than x-1 and x+1. They make sense without a hypothesis of self-conjugacy; hence the lower bound below also holds in the conjugate-integral Pell subfamily.

**Claim.** Necessarily ell>=r. At ell=r all solutions are
```
L(z) = P((z+z⁻¹)/2) + C (z-z⁻¹)^r,
```
where P is the symmetric odd-sample majority polynomial of degree r in the earlier #367 construction and C is an arbitrary scalar. In a quadratic Pell field with conjugation swapping z and z⁻¹, rational evaluation is retained when C is sent to -C by conjugation (and one separately clears integral denominators).

## Proof

The derivative zL'(z) has no constant coefficient, because the formal logarithmic derivative kills the degree-zero monomial. Multiplying by z^ell makes it an ordinary polynomial of degree at most 2ell divisible by (z²-1)^(r-1). Thus ell>=r-1. At ell=r-1, equality of degrees forces this polynomial to be a nonzero constant times (z²-1)^(r-1). The coefficient of z^(r-1) is nonzero because r-1 is even. But that is the constant Laurent slot of zL', impossible. In residue language its differential would require a log z term; it does not have a Laurent primitive.

At ell=r the remaining factor after (z²-1)^(r-1) has degree at most two. Its linear term must vanish, since only it can contribute to z^r, the prohibited middle coefficient. There are therefore two independent derivative directions. The derivative of P((z+z^-1)/2) corresponds to the remaining factor z²-1 (up to a nonzero scalar), using the majority derivative and the identity x²-1=(z-z^-1)²/4. The derivative of (z-z^-1)^r corresponds to z²+1, since z times the derivative of z-z^-1 is z+z^-1. These span. The second primitive vanishes at both ±1; the first has values -1 and 1. The endpoint normalization fixes the first coefficient to one and any added constant to zero. The displayed family follows.

For even r the central-coefficient obstruction disappears at ell=r-1, consistent with the successful even majority construction. For odd r the Laurent correction adds freedom to the integral lift but does not reduce bandwidth. This isolates the role of keeping both Laurent poles, as in [the workshop's marked two-pole response](https://github.com/eliottcassidy2000/abstract-structures), and separates it from the [simple-prime digit choice](https://github.com/eliottcassidy2000/math/blob/232ea7813ece4c25ebaccac1d43f5c95b3f855eb/research/erdos367-log-gain-on-an-already-full-neighbor.md), which is already strong enough to add a logarithm inside the existing exponent.
