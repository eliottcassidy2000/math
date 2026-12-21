# Exact uniform right collars for Mersenne tile lengths

[Three-site tiles](https://github.com/eliottcassidy2000/math/blob/da1e2016741ab73ab8ad437c2b819385aef3feba/research/erdos-gilbreath-tiled-apex-unique-uniform-collar-length.md) admit a uniform one-cell collar and [five-site tiles](https://github.com/eliottcassidy2000/math/blob/3a43c8e0690a39ac520d48fdf006a48898f14bd2/research/hadamard-gilbreath-five-site-collar-no-fixed-length.md) do not. The difference is not that every odd width beyond three fails: **every Mersenne tile length b=2^d−1 admits a one-cell uniform right collar; the only other possibility is no collar, and that works exactly at even marked addresses**. This holds for all integer d≥2, whether b is prime or composite.

Take r tiles of length b with one independently chosen bit at the fixed address m, 1≤m≤b−2; all other bits are zero. Append c common zero bits and put an increasing drift t≥2 on the tape. The literal third row is binary: after the affine term cancels in the second row, its absolute curvatures are in {0,1,2}; an adjacent 0 and 2 would require a constant three-bit word sharing two positions with an alternating one, impossible. Hence later rows use XOR exactly. For depth N=br+c−1, the apex depends on the marks iff a binary submask U of N is one of m,m+b,…,m+(r−1)b, by Lucas's binomial parity rule. In that case its value splits the r choices equally.

## Why one works: carry in the wheel, preserve the named subset

For c=1, N=br is a positive multiple of b. List its set-bit powers modulo b; each residue is one of 1,2,…,2^(d−1). Replace any two copies of a residue 2^j by one copy of 2^(j+1 mod d), recording which original positions were joined. This operation conserves the sum modulo b and reduces the list length. A subset of the compressed list is always a union of disjoint groups of original set bits. On termination the nonempty list has no repetition, and its ordinary sum lies between 1 and b. Since it is 0 modulo b, its sum is b and the list contains every power once. Select the groups from the binary expansion of m. Their original union is a submask U≡m mod b. It lies in the marked interval because U≤N and m is nonzero, so U≤N−b+m. This is a constructive exact read choice, not just an existence count.

## Why every fixed right collar of length at least two fails

Fix c≥2 and T=(c−1) mod b in [0,b−1]. Consider all N obtained by realizing each bit of the binary expansion of T at an exponent congruent to its original exponent mod d. Their submask residues are precisely the ordinary submasks of T, with no repetitions. If T≠0 and m is not a submask of T, take all exponents arbitrarily high; the apex fails. If m is a submask of T, move only the exponents for the bits of m arbitrarily high and leave its complementary exponents at their original positions. The *unique* submask of residue m then has N−U=T−m. But an eligible mark must satisfy N−U≥b+c−1−m. This lower bound exceeds T−m for c≥2.

For c≡1 mod b but c>1, use all d powers once, realizing the bits of m at arbitrarily high exponents and the others at their original exponents. The submask with residue m is unique and N−U=b−m, again too near the end.

## When no collar works

The zero-collar rule for Mersenne b is exactly the submask rule m⊆b−1, i.e. m is even. If m is even, carrying N=br−1 to the distinct residue list gives ordinary sum b−1, and the chosen submask U≡m automatically satisfies U≤N−(b−1−m). If m is odd, take the set-bit powers of b−1 at arbitrarily large exponents within their residue classes; no subset has residue m. In all failure cases the chosen N gives integer r=(N−c+1)/b and r tends to infinity.

This is an affine carrier result, with no primality claim.
