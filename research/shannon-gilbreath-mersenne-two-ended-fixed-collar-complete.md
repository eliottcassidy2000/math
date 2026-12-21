# Fixed two-ended collars: exactly one cell and exactly Mersenne tiles

Extends [the fixed append Mersenne theorem](https://github.com/eliottcassidy2000/math/blob/77314e37681340941062ff7bfa8e38d97cb70052/research/shannon-gilbreath-mersenne-tile-fixed-collar-classification.md) to arbitrary fixed left and right lengths. It also gives a simpler obstruction proof that does not require 2 to be primitive.

Let b>=5 be odd, a=(b−1)/2, and put L left and C right common zero labels around r centered-selector blocks. Set T=L+C, d=br+T−1, R=T−1 mod b. The marked positions are L+a+bi. Thus a selector submask j of d must satisfy
    j ≡ m=L+a (mod b),
    j >= L+a,
    d−j >= C+a.
The binary apex is balanced exactly when such a submask exists. The zeros ensure literal third-row binarity as before. Any common padding labels have the same selector coefficients modulo 2, so the obstruction also applies to their parity apex.

**Theorem. A pair of fixed collar lengths works for every r if and only if b=2^k−1 and L+C=1.** All other pairs fail at infinitely many tile counts.

For any positive integer E<=b, take its ordinary binary expansion. Replace any chosen set bit 2^i by a bit 2^(i+h·ord_b(2)) at an arbitrarily high and distinct position. Then d has residue E mod b, and the residue of each of its submasks is exactly the corresponding ordinary submask of E mod b. This lets us keep one part of E's binary expansion numerically small, while the remaining bits are arbitrarily high, without changing the residue subsets.

Case R≠0: take E=R. If m is not a proper nonempty submask of E, then no admissible address exists (for m=0 or m=R, only empty/full submasks occur). Otherwise E splits uniquely into disjoint bit sets of ordinary sums m and E−m. Necessarily T>=2 unless T=0; when T=0, E=b−1=2a, and a cannot be its submask because the lowest set bit of a is absent from 2a. For T>=2,
    (L+a)+(C+a)=T+b−1 > E.
At least one required boundary exceeds the corresponding ordinary sum. Keep that part's bits at their small ordinary positions and shift every other bit arbitrarily high. The only candidate target submask then violates that boundary. Infinitely many d and hence r result.

Case R=0: take E=b. If m=0, only empty/full submasks can qualify; if m is not a submask of E, none qualify. Otherwise the unique possible split has sums m and b−m. For T>1, the required boundaries sum to T+b−1>b, so again keep the obstructed side small and shift the other part high. For T=1, either m=a or m=a+1; since these are complementary sums inside b, either is a submask of b iff both are. The condition a=b>>1 is a submask of b holds iff b is Mersenne: each set bit of b at positive index forces the preceding bit. Thus non-Mersenne b always fails.

Finally for Mersenne b and T=1, the cyclic carry proof in the earlier theorem works for either end (or simply reflect the tape). Every nonempty zero-sum multiset of the power residues reduces by merging equal atoms to the full set of k distinct powers, and this set splits at each possible residue. The chosen subset and its complement meet the two shortest required endpoint boundaries. This proves the only surviving cases.

No fixed padding trick can therefore repair the non-Mersenne 3→5 transition; 7,15,31,63,... are exactly the surviving odd tile periods. The obstruction is the explicit two-boundary address, not an overall parity density or an assumed prime sequence. The adaptive finite-state repair remains available at every width, and actual consecutive-prime realization is separate.
