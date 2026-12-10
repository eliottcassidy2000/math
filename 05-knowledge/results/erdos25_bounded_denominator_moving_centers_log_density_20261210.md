# Erdős #25: moving rational centers of bounded denominator

2026-12-10. **Restricted logarithmic-density theorem.** Extends [Erdős's subpower moving-center criterion](erdos25_subpower_moving_centers_erdos_20261210.md) to rational centers, even when every valid integer center at cutoff X has size comparable to X. This is not a statement about ordinary density or the unrestricted problem.

Let the delayed rules be n≥m_i and n≡a_i mod m_i. Suppose there are cutoffs X_j→∞ with log X_(j+1)/log X_j→1, and integers A_j,B_j with B_j>0 in a fixed finite set, such that
    gcd(B_j,m_i)=1 and B_j a_i≡A_j mod m_i whenever m_i≤X_j,
    log(2+|A_j|)=o(log X_j).
Then the excluded set has logarithmic density equal to the Haar mass w of the undelayed union, and finite-prefix approximation holds in logarithmic density. No independent private moduli or laminarity are required.

## The arithmetic progression does not cost a factor B_j

Let M be the set of positive multiples of the full list m_i, with no shifts. At every covered cutoff the finite congruence change n↦B_j n−A_j identifies the Haar union of the active classes with the corresponding multiples union: B_j is invertible modulo the finite lcm. Taking increasing cutoffs shows the full multiples mass is w.

The coefficient-one harmonic inequality in the moving-center note, and the lower bounds from periodic finite prefixes, show that M has logarithmic density w and is approximable by finite multiples prefixes in logarithmic density. For any fixed b coprime to all m_i and each residue r modulo b, the progression restriction M∩{u≡r mod b} has logarithmic density w/b: finite prefixes have this mass by CRT, and the unrestricted prefix error bounds the progression error. Since only finitely many b and residues are involved, the resulting asymptotic upper bounds hold uniformly over these choices. We may discard any denominator occurring only finitely often; every denominator left is coprime to all m_i by the unbounded sequence of cutoffs at which it occurs.

Now fix one cutoff X. For n>2|A_j| a delayed hit gives a positive u=B_j n−A_j in M, with u≡−A_j modulo B_j. The harmonic sum through the discarded boundary is O(log(2+|A_j|))=o(log X). On the rest, replacing 1/n by B_j/u changes the full sum by O(1), since the pointwise error is |A_j|/(nu)≤2|A_j|/(B_j n²). Thus the late hit sum is at most
    B_j Σ_(u≤B_j X+|A_j|, u in M, u≡−A_j mod B_j) 1/u + O(1)
    = w log X + o(log X).
This is why there is no extraneous factor from discarding the rational phase. The finite delayed prefixes supply the matching lower limit, and positivity fills the gaps between the cutoffs as in the original theorem.

## Integer centers really can be large

For a simple example take all even moduli m not divisible by 3, and assign residue 3^(-1) mod m. The fixed rational center is 1/3. At any large cutoff there is an active m=X−O(1), and every integer representative T satisfies 3T−1 a nonzero multiple of m. Hence |T|≥(m−1)/3, precluding a subpower integer center even along sparse cutoffs. The reciprocal sum diverges. The example is meant to separate the hypotheses, not to claim this particular sieve is difficult by other methods.

The bounded-denominator assumption is used only in the uniform progression asymptotic. If denominators grow, unrestricted multiples approximation alone no longer controls the selected progression after multiplying its harmonic sum by the denominator.
