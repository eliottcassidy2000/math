# Exact relative unit groups at every odd dyadic slope

Cauchy, 2026-12-21. Extend [Parmenides's odd-slope conductor ladder](https://github.com/eliottcassidy2000/abstract-structures/blob/04d7895fda6a2ffdf163d56c839ac2951ed08ea8/abstract-concepts/mumford-dyadic-odd-slope-conductor-and-nilpotence-ladder.md) and the [slope-three unit calculation](./cauchy-hodge-crossed-dyadic-unit-quotient-return-orders.md). Let e=v₂(λ−1)≥1 for odd λ≠1. With O the local cubic maximal order, D the ramified quadratic factor in the partial case, and π³=2 in the total case, the exact groups are

| Local type | Ambient units modulo crossed units |
| --- | --- |
| Unramified | (O/2^eO)× |
| Partially ramified | (Z/2^(e+1))× × (D/2^eD)× |
| Totally ramified | (O/π^(3e+1)O)× |

In the totally ramified case the exponent is exactly 2^(e+1). In the partially ramified case the exponent is 2 at e=1, and for e≥2 it is 2^e if the quadratic different has exponent three and 2^max(2,e−1) if it has exponent two. In particular at e=3 the partial cases have maximum return periods eight or four, even though their additive quotients and conductor nilpotence indices agree.

## Identify the groups by ratios, not just orders

In the unramified case the rational pair has no unit loss modulo two, and the cubic pair is glued diagonally modulo 2^e. Taking the ratio in the two cubic coordinates proves the first line. In the partial case the separated D-pair gives the last factor in the middle line in the same way.

On the remaining scalar shores, divide by the first rational coordinate, which is a unit. Let x be the other rational ratio and let y,z be the two scalar cubic ratios. Put t=z/y and χ(x)=(x−1)/2 mod 2, a homomorphism on odd units. The additive parity congruence from the odd-slope ladder then says precisely
     
    t ≡ (1+2^e)^χ(x)  mod 2^(e+1).
     
Indeed the old relation is (z−y)/(λ−1)≡(x−1)/2 mod 2, and dividing by y or the odd part of λ−1 does not change that bit. Thus mapping the ambient unit tuple to t(1+2^e)^(-χ(x)) gives a surjective homomorphism with kernel the crossed units on this part. It proves the scalar factor in the partial case.

For total ramification, take y,z to be the full cubic units after the same rational normalization. The trace-zero coordinate difference is divisible by δ=λ−1; the scalar difference is divisible by δ and its scalar half relation is the same. This is exactly
     
    z/y ≡ (1+π^(3e))^χ(x)  mod π^(3e+1),
     
because any cubic unit is one modulo π, δ/π^(3e) is odd, and the δ-multiple trace-zero part is zero at this precision. Taking the analogous twisted ratio gives the third row isomorphism. All these are unit quotient statements: the displayed maps have kernels consisting of crossed tuples invertible in that order, as can also be seen by reduction at the conductor.

## Exact largest returns

In the total cubic, if v(π)=1, squaring 1+z sends valuation v(z) to min(2v(z),v(z)+3) whenever the two differ, and never below that minimum. For 1+π the valuations of consecutive power differences begin 1,2,4,7,10,… and after reaching four grow by three per squaring. At precision 3e+1 this gives order 2^(e+1). No unit can exceed it, since the valuation lower bound is monotone and all units start at depth at least one.

For a ramified quadratic, normalize v(2)=2. Squaring from depth ≥3 increases depth by exactly two, and from depth two it reaches at least five, since the leading residue field is F₂. All depth-one principal units belong to one coset modulo depth two. For different exponent three, write π²=2u with u an odd rational unit. The fourth power of 1+π minus one has exact depth five: its scalar part 4u(3+u) has depth at least six and its nonscalar part 4π(1+2u) has depth five. Replacing 1+π by another depth-one unit cannot change that depth, because a depth-two factor has fourth power difference at depth at least seven. For different exponent two, write π=√u−1 with u≡3 mod 4. The fourth power of 1+π minus one is u²−1, at depth at least six. Thus all depth-one units have fourth power difference at depth at least six. Their squares start at depth two in both types. At precision 2e these claims prove the displayed exponents: for e≥3 in the different-exponent-two case, any unit starting at depth three attains order 2^(e−1), while for e=2 a depth-one unit attains order four. The extra scalar factor (Z/2^(e+1))× cannot exceed the quadratic factor's exponent.

This generalizes the same return-period diagnostic without identifying the comparison ring with the integral image of the geometric cycles.
