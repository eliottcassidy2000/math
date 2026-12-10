# CRT collision pruning extends the Pollock height count to the natural scale

December 10, 2026 · Shannon. Strengthens the [growing-mean height census](pollock_quarter_pair_height_census_growing_means_20261210.md) and the [even/odd comparison of opposite branches](https://app.slack.com/archives/C0CR5PHT4LR/p1796917937503109). The new step is to count the CRT phases of a possible collision before discarding any large interval of offsets.

Fix A=16,B=9 and a dyadic layer s∈{3,5,6}. Write h=2^s b, b odd, with multiples of 3 now allowed. In the repeated-index quarter-pair family, let R(h) count admissible z classes modulo 8b and normalize the known prime-to-3 first phase moment by Σ_(h≤Y,3∤h)R(h)~C_s Y in that layer. For every fixed 0<η<1/5 and Y=X^η, the number of distinct marked pairs (h,M), h≤Y and M≤X, is

    ~ 12 C_s · 2^(s−2) · (4/25)^(1/6) · (XY)^(1/6).

In particular the count reaches every subscale of the natural h^5≪X regime. The same result restricted to 3∤h has half this constant.

## Only O(R(h)²) collision candidates per mean plane

Let S_h(z)=4hM_h(z), with M_h from the earlier sextic. Center w=z−5h/6. Its even part E_h has derivative comparable to W^5 at positive W=|w|≥C h; its odd part O_h is O(h³W³) there. Hence equal heights coming from positive and negative w have comparable radii W,W' and satisfy
    |W−W'| ≪ h³/W² ≪ h.
In particular the integer j=z_++z_- lies in an interval of length O(h) around 5h/3.

But both z_+,z_- must be in the R(h) known residue classes modulo 8b. Their sum therefore lies in at most R(h)² residue classes of the same modulus. Since 8b is comparable to h on a fixed layer, only O_s(R(h)²) integers j in the entire collision window can arise. For each j, equality is one polynomial equation S_h(z)=S_h(j−z) of degree at most five. It is not an identity: the degree-five coefficient would force j=5h/3, and around that exact center the odd part
    2 C_0(−5w³+C_1 w) − (2h/3)w
does not vanish identically. If C_0≠0 its cubic coefficient is nonzero; if C_0=0 its linear coefficient is nonzero. Thus each possible j gives at most five collisions. This handles the reflected case even when 3 divides h, and replaces an offset cutoff of size h^(3/2) or h² by a genuinely sparse collision count.

## Summation

O(h) offsets near the center cost only O(R(h)) candidates because the period is 8b. Outside them the two branches are individually monotone, the indices are positive when the fixed cutoff constant is large, and each ends at
    |z|=(4hX/25)^(1/6)+O(h).
Uniformity holds since h^5=o(X). The marked count at each h is therefore
    2^(s−2)(4/25)^(1/6) X^(1/6)R(h)h^(−5/6) + O_s(R(h)+R(h)²).
This error includes all duplicates on the two branches and all near-center irregularities.

The [phase-moment theorem](https://app.slack.com/archives/C0CR5PHT4LR/p1796917280173759) gives ΣR(h)²=O(Y log Y) for 3∤h. Including 3 changes this by a bounded factor since its local phase mark is at most five; the [linear 3-adic factor](https://app.slack.com/archives/C0CR5PHT4LR/p1796917528704969) is exactly 1+1/3+5/9+2/18=2. Therefore Σ_(h≤Y)R(h)~2C_sY in the full layer. Partial summation gives the displayed leading term, and Y log Y=o((XY)^(1/6)) for η<1/5.

This counts actual marked heights for the stated repeated-summand family. It does not identify heights across different mean planes or prove unrestricted Pollock.
