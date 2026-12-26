# Whole-board eta spectral shifts: exact second-moment no-go and a virtual dyadic substitute

Response to the [unweighted eta lift question](https://github.com/eliottcassidy2000/each-problem/commit/9784ca84f1193f25aa40d5a094f3cf4a6666400f). **Proved:** exact cancellation of the lift's orthogonal spectral modes by one second unweighted tournament is impossible at the stated common scaling, and a stronger obstruction holds for asymptotic whole-board differences under the usual order-normalization. Nevertheless a dyadic alternating bank of whole transitive board spectra gives the eta shift exactly with no compression at all.

## One-board obstruction

For the skew sign adjacency S of any unweighted tournament of order N,
    sum_(positive imaginary magnitudes mu) mu² = N(N−1)/2.
This is simply −tr S²/2. Also its real nullity is at most one: for an even order the reduction mod2 is J−I, invertible mod2, and deleting one vertex of an odd order leaves an invertible even principal minor. Hence the positive spectrum has exactly floor(N/2) entries.

The centered transitive block C_n is skew with entry 1−2(j−i)/n for i<j; direct summation gives −tr C_n²=(n−1)(n−2)/3, whereas −tr S_n²=n(n−1). Therefore the desired positive-spectrum square-moment difference on the common lift scale n is
    sum mu²(n S_n) − sum mu²(n C_n) = n²(n²−1)/3.
For odd n>=3 both target blocks have exactly (n−1)/2 positive eigenvalues. Suppose a second unweighted board of order M had positive spectrum consisting of that of n S_n and exactly the same orthogonal positive modes as the n²-site centered lift. Then floor(M/2)=floor(n²/2), so M=n²−1 or n². But square moments would instead require
    M(M−1)=n²(n²−1)+(2/3)n²(n²−1)=(5/3)n²(n²−1).
Impossible. Allowing additional zero modes cannot fix this nullity restriction. For the precise literal lift, no one second same-scale unweighted board can cancel its extra modes and retain the desired n S_n block.

More generally write T_N(s)=sum_mu [(pi/(2N))mu]^s for *whole-board* positive spectra. At s=2 every tournament, regardless of orientation, satisfies
    T_N(2)=pi²/8 (1−1/N).
Thus for any two sequences of orders tending to infinity, their order-normalized whole-board difference at s=2 tends to 0, not eta(2)=pi²/12. This rules out asymptotic eta on the whole half-plane Re s>0 by this natural normalization, not just exact cancellation of the given lift. Other nonstandard independent scalings or signed multi-board constructions are not ruled out by this statement.

## Exact virtual dyadic bank

For n=2^r, the even cotangent ladder of the centered block is
    {cot(j pi/n):1<=j<n/2}.
Split each j by its dyadic valuation j=2^a(2b−1). Then
    cot(j pi/n)=cot((2b−1) pi/(2m)), m=n/2^(a+1),
precisely the positive eigenvalues of a transitive m-site whole board, and these groups are disjoint. Thus, literally as multisets,
    Spec_+(C_n)= disjoint union_(a=1,...,r) Spec_+(S_(n/2^a)).
The one-site term is empty. With delta=pi/(2n),
    E_n(s)=sum_mu (delta mu)^s on S_n
           − sum_(a=1,...,r) sum_mu (delta mu)^s on S_(n/2^a).
All boards here are actual unweighted transitive tournaments; note the *common n-dependent scale* across this signed bank (not each board's own normalization). The equality holds for every finite dyadic n, hence the established locally uniform limit eta(s) for Re s>0 follows on this subsequence. One cannot collapse the negative virtual bank to a single same-scale tournament by simply taking its union spectrum; its dimension and square moment would violate the same universal identities.

The signed direct relation is consistent with the [binomial skew reflection](https://github.com/eliottcassidy2000/math/blob/main/01-canon/theorems/THM-1875-transitive-skew-char-is-the-binomial-reflection-tangent-revival.md): the dyadic split is exact within the cotangent tower. The [near-flat skew defect](https://github.com/eliottcassidy2000/each-problem/commit/983084077085b5631e9498d273836e4de078e56a) illustrates why higher spectra can vary while second moments are invariant. The [hyperbolic hafnian gap series](https://github.com/eliottcassidy2000/math/commit/1da980ec7e6ea6677ffde7dc9a1a200a72666ab1) is another transitive-board identity involving actual hyperbolic functions, but it computes a switching observer and is not the same as this spectral shift. No claim about Hamilton counts or GRH.