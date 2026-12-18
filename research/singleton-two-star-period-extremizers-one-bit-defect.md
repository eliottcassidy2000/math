# The period-maximizing two-star verifiers have only one-read gaps

The [exact largest-period theorem](https://github.com/eliottcassidy2000/abstract-structures/blob/b0887f9e83e8946f70f31641c5b7edc0c9b0fb64/abstract-concepts/two-edit-paired-verifier-exact-largest-period.md) puts every sufficiently large paired two-edit extremizer on two opposite stars, each with only one minority probe. The full cost curve of these boards is exact: **at every nonexact level the gap costs just one extra read**, with a direct quotient-and-remainder cover. This holds for every two-opposite-star size, not only for the coprime imbalances that maximize the period.

Take opposite stars with a and b majority leaves, a,b≥2, each star's single center in the other shore. Install the baseline shore and its complement, and both versions of every center–leaf swap. Write Q=ab−1 and g=gcd(a−1,b−1). The exact levels are the multiples of Q/g: at cost 2k each swap equates the two weights, so constants y and x on the two components obey (a−1)y=(b−1)x. The common shore total is y+b x, giving the indicated generator. Over the reals slope two follows by scaling this positive weighting.

## One extra read universally suffices

Make shore A have weight k+1 and shore B weight k. The paired swap constraints now say that the weight on an A probe minus the neighboring B weight must be 0 or 1. Let y be the B center of the a-leaf star, and x the A center of the b-leaf star. Set i of the A leaves to y+1 and the rest to y. Set j of the B leaves to x−1 and the rest to x. The exact equations for the two shore totals are

    y+b x−j=k,       a y+x+i=k+1.

To solve them for k≥1, choose

    x = ceil(((a−1)k−1)/Q),
    u = Q x−(a−1)k+1,
    j = floor(u/a),      i = u mod a,
    y = k+j−b x = floor((k+1−x)/a).

Indeed 0≤u<Q, so 0≤j≤b−1 and 0≤i≤a−1, and the displayed formula for y follows by substituting u=a j+i. Also 0≤x≤k, hence y≥0. If x=0, the only possible case k≥1 is a=2,k=1, giving u=j=0, so no negative leaf is used. At k=0, a single unit on any A leaf works directly. These weights satisfy all paired swaps; each leaf class was built to differ from its center in the allowed direction. The construction uses only binary integer divisions and assigns no more reads than 2k+1.

Thus the defect is zero on Q/g and one elsewhere, including for the exact largest-period banks. A large least period does not force deep gaps. For example a=b+1=16 gives Q=239, uses 33 probes, and needs 2k+1 exactly when 239 does not divide k. This is a repeatable paired-swap verifier result, not a fixed Rule 30 bank.
