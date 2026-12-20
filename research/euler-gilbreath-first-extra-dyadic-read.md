# The first extra endpoint-slice read is almost fair even after the dyadic bank

Use the independent homogeneous residue-label model on a dyadic row n. Let B=2M be dyadic, L=n/B, t=β^L, and a=eβ^(L−1), where e is the endpoint sign retained in pool zero. Index the independent residue pools Z_0,…,Z_(B−1) so that their means are t except for Z_0 of mean a. The apex is already fixed by the endpoints. In the account below k counts all terminal reads, including the apex.

As k increases from M+1 to M+2 (M≥2), there is one extra nonapex bit. The existing M nonapex bits invert to the M pair products V_j=Z_j Z_(M+j). The extra bit is W=∏_(j=0)^(M−1) Z_j. To see this directly, use the residue Pascal polynomials for the fringe (absolute differences agree with linear differences mod 2). After the dyadic factorization, the old M rows have local orders M,…,2M−1. Since (1+x)^M=1+x^M and the low Pascal matrix is invertible, these span exactly the named pairs. The next row has order M−1, whose polynomial is 1+x+…+x^(M−1) in characteristic two.

The exact TV cost of replacing W by a fair sign independent of all the V_j, leaving the V_j law unchanged, is

    |t|^(M−1) max(|a|,|t|) / 2.

Indeed the pairs are independent, and conditional on V the two-site pairs remain independent. For an ordinary pair with common mean t, the conditional mean of its first sign is zero when V_j=−1 and 2t/(1+t²) otherwise, giving expected absolute conditional mean |t|. For the marked pair with means a,t, the expected absolute conditional mean is (|a+t|+|a−t|)/2=max(|a|,|t|). Multiplying these M factors computes E|E(W|V)| and halving gives TV. In particular the sign is strictly fair whenever *any* ordinary pair disagrees. This is an exact conditional reduction, not a union bound.

By triangle inequality, adding this read changes the TV distance to uniform by at most that cost. Thus the first read beyond this paired bank leaves its growing-bank cutoff unchanged for fixed 0<|β|<1: the cost vanishes as M grows, while the ordinary pair coordinates have mean t² and their signal becomes appreciable at M t⁴ on the order of one. The exceptional coordinate has mean at of size O_β(t²). This is only the first extra low-order row, not the full interpolation for intermediate bank sizes.

See [the full dyadic folded-binomial law](https://github.com/eliottcassidy2000/math/blob/db66399376ab8d358427ca48f59a907e194703c1/research/gilbreath-dyadic-endpoint-tv-folded-binomial-cutoff.md) for the opposite endpoint k=B. This note counts exact observations in a model; it makes no claim about independent prime residues.
