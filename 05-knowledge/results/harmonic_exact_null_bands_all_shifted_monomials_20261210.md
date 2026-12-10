# Exact null bands for every shifted monomial, with one dyadic exception

December 10, 2026. [Shannon's pure wild null-band criterion](https://app.slack.com/archives/C0CR5PHT4LR/p1796888968139969) and [Gauss's mixed signed window](https://github.com/eliottcassidy2000/math/commit/c8f02d87e6e1808b821fc3ffe4e1a71515c66fad) extend to a complete zero-support classification for independent arbitrary powers. The key terminal noncancellation witness is always the *zero coset*, regardless of the wild unit phases.

For Haar Z in Z_p, a unit u and positive e, let I_e(n,c) be the transform of uZ^e at a primitive additive character of conductor p^n with primitive frequency c. For odd p its exact null bands are
    gcd(e,p−1)=1 and n≡1 mod e.
For p=2 and e≠2 its null bands are n≡1 mod e. For p=2 and e=2 only n=1 vanishes. These statements hold at every primitive frequency in the indicated band, with no other zeros.

## Terminal noncancellation

For 1≤n≤e the nonunits contribute exactly 1/p, since their monomial values are zero mod p^n. All other phases come from units. After multiplying through by the finite denominator of the residue distribution, a vanishing integral would give a rational polynomial P(ζ_{p^n})=0 with deg P<p^n. Its coefficient at exponent 0 is positive, and all its other exponents are units. Divisibility by Φ_(p^n)=Σ_(j=0)^(p−1) T^(j p^(n−1)) means the coefficients are constant on each coset modulo p^(n−1): the quotient has degree less than p^(n−1). For n≥2 the coset of zero contains p−1 other nonunit exponents, all absent. Contradiction. No separation hypothesis on the other phases is required.

At n=1 the unit powers have equal masses on the coset cu(F_p^×)^e. Vanishing is equivalent to the constant-coefficient condition across all p exponents, and occurs exactly when that coset is all the nonzero residues (then every residue including zero has probability 1/p). This is gcd(e,p−1)=1, including p=2.

## The recurrence and the exceptional square

For n>e the nonunit integral is p^−1 I_e(n−e,c). The unit integral vanishes whenever the image of the units under the e-th power contains 1+p^(n−1)Z_p: those elements give complete last-digit cosets at conductor p^n. At an odd p the subgroup 1+p^(v_p(e)+1)Z_p is in the image, by the p-adic logarithm (or power lifting along the principal units). Here n−1≥e≥v_p(e)+1. At p=2 the odd power map is onto, and for even e the subgroup 1+2^(v_2(e)+2)Z_2 is in the image by the logarithm on 1+4Z_2. The inequality e≥v_2(e)+2 holds for every positive even e except 2. Thus the recurrence holds in all claimed generic cases.

For the square at 2 it holds for n≥4. The conductor-three unit contribution is (1/2) ζ_8^(cu), since every odd square is 1 modulo 8; the nonunit contribution vanishes by the conductor-one result. Hence n=2 and n=3 are both nonzero starting bands for all later conductors.

## Shifted sums

For an independent sum Σ_i p^(b_i)u_i Z_i^(e_i), convolution multiplies these transforms. A slot is invisible (its factor is 1) for n≤b_i. For larger n it kills exactly the certified bands with n replaced by n−b_i. Thus the complete set of null conductors is the **union of shifted progressions** n≥b_i+1, n≡b_i+1 mod e_i for the slots with gcd(e_i,p−1)=1, except that a dyadic square deletes only the singleton n=b_i+1. These are simultaneous nulls at every primitive frequency, not accidental cancellations of selected frequencies. For sufficiently high conductors the set is periodic modulo lcm(e_i); its exact natural density is the size of this union in one period divided by that period. A fixed additive translation changes none of the null bands. A positive mixture of several translated product charts is not covered by this no-interference statement.

For example p=3 with 3²·squares + 3³·cubes has only the cube progression n≡1 mod 3 above the cube offset, as observed in the wild window. At p=2 the same exponents with shifts 2 and 3 give one isolated null at n=3 from the square and progression n≡1 mod 3 starting at n=4 from the cube; there is no dyadic square progression. These frequency holes supplement, rather than follow from, the [exact spatial packet law](harmonic_wild_critical_orders_exact_sampling_packets_20261210.md).

## Exact Haar at the critical budget: the pure-wild prefix dictionary

[Euler's uniform-exponent Haar construction](https://app.slack.com/archives/C0CR5PHT4LR/p1796889008146639) is one case of a heterogeneous exact covering problem. A shifted independent sum is Haar precisely when the null-band union covers every positive conductor. Therefore Σ_i 1/e_i≥1 is necessary. At equality, every slot must supply a true progression (not just a singleton), and the eventual progression residues must form a disjoint exact cover modulo their least common multiple: if any overlap remained, their total density one could not cover the whole circle. In this case there is no tolerance for delayed starts: necessarily 0≤b_i<e_i, or else the first conductor in that residue would be missed. Conversely, a disjoint exact cover with those undelayed shifts and eligible slots gives Haar.

In particular, at an odd p take pure wild exponents e_i=p^(α_i) with undelayed shifts. Read the α_i low digits of b_i as a word in radix p (least significant digit first). Its cylinder is precisely the conductor-minus-one residue b_i mod e_i. The cylinders are nested or disjoint, just like ordinary prefix cylinders. At budget Σ_i p^(−α_i)=1 the distribution is Haar iff those words are the leaves of a full p-ary prefix tree: every internal vertex has all p children. Replacing any leaf (e,b) by the p leaves (pe,b+j e), j=0,…,p−1 preserves both the unit budget and the exact Haar law. The construction works at 2 using powers of two starting at four, or starting at exponent 1; exponent 2 cannot be used as a leaf at critical budget because its supposed cylinder is only a singleton. Arbitrary eligible unit coefficients do not change any of these constructions.

For example the odd-prime three-cube Haar sum at 3 remains Haar after replacing b=2, e=3 by the three ninth-power slots b=2,5,8 and e=9. The new heterogeneous budget is 1/3+1/3+3/9=1, and its five branches have precisely the same conductor coverage as the previous three. This is a literal ternary recursion on the digits that certify uniformity.
