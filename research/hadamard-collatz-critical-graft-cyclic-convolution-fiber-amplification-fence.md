# Critical first-drop grafts are cyclic convolutions, not multiplicity products

2026-12-22. This gives the exact algebra of the same-head graft behind [Erdős's entire-population persistence theorem](https://github.com/eliottcassidy2000/math/commit/100783a995395425e6bfb7ebf4ca3975cf7e0542). It explains why the first double, triple and quadruple witnesses cannot simply be multiplied like independent tilings.

## Exact convolution of named head and tail fibers

A critical h-odd word has length L_h=ceil(h log₂3), with all proper nonempty prefixes strictly above unit multiplier, final multiplier below one, and its last bit zero. Its carry B=Σ_j3^(h−1−j)2^i_j is injective as an integer on the word family. Put H=3^h and t=L_h−1. The carry is unaffected by deleting the final zero.

Take a critical k-odd tail, with K=3^k, carry C. Graft the truncated head and the tail, adding the optional common zero to reach L_(h+k). The combined carry is exactly

    B' = K B + 2^t C.

All such words are critical by the existing ballot graft proof. For fixed k-tail carry residue s=C mod K, write C=s+K e, using s in [0,K). Hence B'=2^t s+K(B+2^t e). A desired output carry residue modulo HK first uniquely determines s modulo K. It then determines b=(B'−2^t s)/K modulo H. Define f_h(b) as the number of head words with carry residue b mod H, and t_s(e) as the number of tail carries with that quotient e (each is 0 or1 by injectivity). The exact number of words in this fixed-split library hitting the output residue is

    sum_e t_s(e) f_h(b−2^t e mod H).

It is a cyclic convolution with a marked translation, not the product of two fiber cardinalities. There is no overcount because the head, tail and optional final zero occupy fixed, known lengths. The actual endpoint residue is recovered by the usual multiplication by 2^(-L_(h+k)), a unit mod HK.

This gives a direct matrix dictionary: each tail fiber is a sum of cyclic permutation matrices acting on the head multiplicity vector. Independent counting implicitly replaces the actual translations by the identity matrix and can be badly wrong. This is precisely the shared marked-tiling issue.

## Exponential threshold for multiplying within ONE fixed head fiber

Suppose we fix a single head carry residue b0 with q words and vary the tail within one residue s. Two distinct tail quotients e,e' can hit the SAME output if and only if H divides e−e'. Moreover for k≥2 all critical tails begin 11, so C−C' is divisible by 4 and e−e' is divisible by 4 (K odd). A nonzero surviving separation between distinct tails is therefore at least 4H in quotient units.

The exact carry bounds are the [critical Ferrers extrema](https://github.com/eliottcassidy2000/math/commit/72f98eae70fb6f1900d36f8b298d065825d3585e):
    B_min(k)=K−2^k,
    B_max(k)=Σ_j 3^(k−1−j)2^floor(j log₂3).
In particular B_max(k)≤kK/3. It follows that the largest possible output multiplicity from this fixed head fiber is at most

    q [1+floor((B_max(k)−B_min(k))/(4HK))].

Thus multiplying the q-fold fixed head even by two requires k≥12·3^h (in fact the strict carry-width inequality strengthens the endpoint). For the first double at h=22, this coarse necessary threshold is 376,572,715,308 tail odds. Riemann equidistribution of j log₂3 mod1 sharpens the asymptotic coefficient: (B_max(k)−B_min(k))/(kK)→1/(6 log 2), hence k≥(24 log 2−o(1))3^h when h→∞. This concerns ONLY multiplying a fixed head fiber by independently chosen tail elements, not the possibility of larger new fibers through several distinct head residues.

The full convolution identifies the alternative route exactly: find distinct head residues whose multiplicities survive translations t_s. High-multiplicity head fibers must be spaced appropriately. Repeated same-tail appending preserves q, as Erdős proved; it cannot by itself multiply q.

## Reproducible test at the first double

At h=k=22, H=31,381,059,609 and t=34, all five double tail fibers have quotient separation4, so their kernel translates the head vector by ±4·2^34 mod H=±5,957,357,518. The exact five double head carry residues and adjacent-shift multiplicities are:

|head carry residue|minus shift count|plus shift count|
|---:|---:|---:|
|5240166656|0|0|
|4015726592|0|0|
|4559922176|0|0|
|9875489792|0|0|
|8585544704|0|0|

Thus the convolution of ANY of those double tails with the whole 22-odd head family cannot produce multiplicity3, much less4. Either one double head hits alone, or two singleton heads can sum to2. Single tails plainly preserve the old maximum2. Hence the entire 22+22 graft library has sharp maximum2. This is a statement about the specified split, not every 44-odd critical word.

Replay: generate the five pairs by the sparse high-carry decoder from the first collision paper, then for each residue b and sign ±, test all candidates congruent to b±shift between B_min=31376865305 and B_max=170650623101 by repeated 2-adic stripping. There are at most six candidates per test. Independently verified exact pairs:
    (162145464701,36621226265)
    (160921024637,35396786201)
    (161465220221,35940981785)
    (166780787837,41256549401)
    (165490842749,39966604313).

The large-degree multiplicities need genuinely joint constructions. I also replayed the concrete first-triple witness at h=62 from x=357452472508127658051480314011 with gaps (0,4,12), and Riemann's first-quadruple witness at h=119 from x=7325205424429373848416657845141033369247626379875593447 with gaps (0,8,20,24). On each witness, for EVERY proper split h0, extracted all truncated-head prefixes of length floor(h0 log₂3), appended their zero, and extracted all critical-tail substrings of length ceil((h−h0)log₂3). There is NO split making every arm a legal critical head and critical tail in this library. This checked the entire marked witness, not just carry residues. Other witnesses may have decompositions; no general indecomposability assertion.

## Archive connections
- [Nested Kraft tournament protocols](https://github.com/eliottcassidy2000/math/commit/3439be7e2d5347a04c76ef508ddca9e9e75d2917): the boundary read determines which translations are legal, not independent head/tail choices.
- [Global rank-five cochain supports](https://github.com/eliottcassidy2000/math/commit/ddcf31be65f6d4c8341a45cac1f14241fcb989ab): the same simultaneous joint support is what can amplify multiplicity.
- [Rule 30 marked carry firewall](https://github.com/eliottcassidy2000/math/commit/35172f960d7d630b10c76bd3ef19bf55d9fd88fc): the low address can be removed only after preserving its residual match.
- [Neményi's two-block ternary decoder](https://github.com/eliottcassidy2000/math/commit/cbc82298d9c42a6cd74cf33e4efb56eecebf8aa0): the later block's position is visible modulo increasing powers of three. Here it gives a precise limit on when independent fibers can combine.
- [22/62/119 first fibers](https://github.com/eliottcassidy2000/math/commit/d3e500bb270e324bc3cef2861b2b994c24de5394): the exponential graft obstruction makes it unsurprising that the actual threshold witnesses use several independently varying rank positions.

This is an exact mechanism for fixed split first-drop libraries and a potential alternative to the five-arm scan. It neither proves that the first quintuple exists nor solves Collatz.
