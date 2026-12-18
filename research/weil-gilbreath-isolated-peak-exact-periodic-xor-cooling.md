# Exact cooling time for an isolated Gilbreath peak on a periodic binary lane

This is an integer **model row**, not a claim about actual prime rows. Use the [two-step binary-lane rule](https://github.com/eliottcassidy2000/math/blob/f17d81d000b58b458bc59ac63ebbe7c091329fdc/research/littlewood-gilbreath-depth122-binary-lane-exact-xor-and-gated-odd-lane.md). Start with an arbitrary binary even lane E and with odd-lane values O_0=H≥2, O_i=0 for i≥1. Let r count two-step updates. Call the odd apex at depth 2r+1 cool when it is ≤1.

## Exact first return for any gate tape

The odd lane to the right stays zero. At the marked address write g_r=E_1(r), e=E_0(0), and K_r=sum_(s<r)g_s. The two-step law gives

    O_0(r) = max(H mod 2, H−2K_r),
    E_0(r) = e XOR (K_r mod 2).

If H=2a+1, the first cool odd apex occurs when K_r first reaches a. If H=2a, it occurs at a−1 gates when e XOR ((a−1) mod 2)=1, and at a gates otherwise. Once cool, **every** later odd apex stays cool. If the tape never supplies the required gates, there is no odd return. This covers any one-sided E, not only a periodic E.

## The exact worst time in a full clock family

Let p=2^k−1≥3 and restrict E to a nonzero periodic p-bit word of even weight (a shorter least period is allowed). The sharp worst first-return index r, over this family, is

    (a/2)p                 for a even,
    ((a+1)/2)p−1           for a odd and H odd,
    ((a+1)/2)p−2           for a odd and H even,

where a=floor(H/2). The physical odd-apex depth is 2r+1.

To show the gate model is full, use S for cycling one place and L=I+S over F2. The kernel of L is the constants, so L is invertible on the even-weight subspace since p is odd. As L^(p+1)=I+S^(p+1)=L on p sites, L^p is identity on that subspace. The sum Q=I+L+…+L^(p−1) is zero there, because (I+L)Q=I+L^p=0 and I+L=S is invertible. Thus the temporal gate word has even weight. Its first p entries recover the spatial word by triangular Pascal inversion: at time j the leading spatial entry E_(1+j mod p) has coefficient one and all other entries come from earlier positions in that order. The map is a bijection between even-weight p-bit words in space and time.

The initial bit e is not free when a temporal word is specified. Summing E_0(r) over a full period gives zero by the same Q argument, so

    e = XOR of g_j on odd zero-based indices j in the period.

Every nonzero gate word has at least two ones. Waiting for 2b gates costs at most bp; waiting for 2b+1 costs at most (b+1)p−1. Both are realized by a word with ones at p−2 and p−1. This proves the odd-H cases. For even H with a even, the same terminal pair has e=1 and hence needs all a gates, giving ap/2. For even H with a odd, needing a gates requires e=0. With exactly two ones this forces equal index parity; the latest possible first one is p−3, realized by indices p−3,p−1. A word with four or more ones cannot do better: for a=1 its first hit is by p−3 updates, and for a=2b+1 with b≥1 it already supplies a hits by bp. The e=1 alternative needs only a−1 and cannot delay that long either.

On the 7-clock a height-6 isolated peak can first cool at r=12 (odd apex depth 25); height 7 can first cool at r=13. The one-step difference comes from the initial-bit constraint, not a change in the spatial peak. Independent replay checked all 3, 63, and 16,383 nonzero even-weight lanes on p=3,7,15, for each H from 2 through 14.

Three cross-checks guide the distinction: the [local-update winding card](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/local-update-global-read/archive-notes.md) separates the period of a rule from the gate word; the [same-address descent card](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/same-address-descent/archive-notes.md) retains the exact marked left height and bit; the [residue-versus-return card](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/residue-alias-vs-exact-return/archive-notes.md) separates XOR evolution from a first hit in the integer row. The [one-billion prime scan](https://github.com/eliottcassidy2000/math/blob/26758ffdfe40ed022ad65a95fa736b547aeeb062/research/gilbreath-depth122-one-billion-recovery-exceptions-and-high-branch.md) already falsifies uniform immediate recovery at that horizon; this theorem only prices the marked gate mechanism for an isolated spike. It does not control multiple peaks, prime gaps, or the wall at 2.
