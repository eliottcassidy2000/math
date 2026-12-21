# Bounded differences of shift origins keep the aligned odd-frequency power

The [carry-threshold power saving](https://github.com/eliottcassidy2000/math/blob/8699ee7ef261b75b12c5c9f526ccc923048d332a/research/gilbreath-carry-threshold-mixed-shift-fourier-power-saving.md) allows arbitrary unrelated origins. A short cluster of origins has a stronger bound, obtained by taking one common lower register. Uniformly over all mask indices and over intervals of length L, if the diameter of the origins is D, then an intersection (or XOR of R masks) has odd-frequency size
[
O_{R,\zeta}\left((D+1)^{1-\alpha}L^\alpha\right)
\quad (\alpha>0),
]
where α is the sharp aligned one-mask exponent for the fixed odd-order root ζ. For order three, the bound is
[
O_R\left((D+1)\log^2(2+L/(D+1))\right).
]
These bounds may always be truncated at L. D is the diameter, regardless of the common translation of all origins. In particular, fixed D retains the full aligned power for every larger odd order, and produces at most a squared logarithm at order three.

Translate the least origin to zero and take a power of two B strictly bigger than D, with B≤2(D+1). It suffices to consider L≥B. Write i=B y+r, 0≤r<B. For each fixed r every lower-bit constraint on (i−h) is constant. The surviving upper-bit conditions involve only y or y−1 depending on whether r≥h. Their masks merge separately into one k and one l, so the problem reduces to an intersection of a mask at y with another at y−1, on an interval of length O(L/B), and at phase ζ^B.

For y≠0 put t=v₂(y). The bottom t bits of y are zero and of y−1 are one, then bit t is one in y and zero in y−1. All bits above t coincide exactly. Each of the two lower constraint sets therefore either kills this valuation class or becomes automatic. On the class y=2^(t+1)z+2^t, the upper combined constraint is now a single Lucas mask in z on an ordinary interval. The phase ζ has merely been raised to another power of two, so its aligned exponent α is unchanged. For t≤floor(log₂(2+L/B)) sum the single-mask estimates for windows O(1+L/(B·2^t)). For α>0 this is a geometric sum plus O(log(2+L/B)), hence O((L/B)^α). For α=0 the bound O(log(2+L/B)) per class instead gives the squared logarithm. Larger valuation classes together occupy O(1) sites, since all such y are multiples of a common power of two exceeding a constant fraction of L/B. This also handles y=0. The argument works on negative indices with residues modulo powers of two. Finally sum over r and, for XOR, use its finite inclusion-exclusion expansion.

The single-mask arbitrary-window estimates follow by at most two aligned blocks per scale, using [the sharp aligned formula](https://github.com/eliottcassidy2000/math/blob/94469d3002c0ffe7755695f44261c9c7298b0b14/research/hadamard-gilbreath-sharp-all-odd-frequency-mask-exponents.md) and [the logarithmic boundary result at order three](./euler-gilbreath-shifted-period-three-log-fourier.md). The fixed D power exponent at p>3 is sharp since one may keep just one nonzero mask. At p=3 a gap remains between logarithm and squared logarithm. This refines short-origin certified lanes, not prime adjacency.
