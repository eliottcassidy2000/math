# A second-moment bound for maximal repeated prime mass

The [all-width maximal law](https://github.com/eliottcassidy2000/math/blob/ff9084185ad2e0e368775c9447ba71ba4fe4c834/research/erdos935-unconditional-all-width-maximal-square-reserve.md) gives a first moment for M_K(n)=sup_(K≤k≤X) B(n,k)/k, where B is log mass from primes above k with valuation at least two in the consecutive product. The following second moment improves the exceptional count for high loss:

    Σ_(X≤n<2X) M_K(n)^2 ≪ X(log X)^2/K² + X
    #{n : M_K(n)>η} ≪ min(X/(η K), [X(log X)^2/K²+X]/η²).

The second inequality takes the better of the earlier first moment and this second moment. More usefully, the proof below supplies a **truncated** estimate for prime bases at most Y; at width scales t where Y is small enough, the X term can be removed. The all-prime inequality is a control bound, not a sharp moment estimate.

At scale t≤k<2t, use the marked length-2t block and threshold p>t as before. For a fixed prime p, every interval of length 2t contains at most one multiple of p² (as p>t and t≥2). The total valuation at such a site is at most log(4X)/log p. Write A_p(n) for its indicator, and restrict to t<p≤Y≤sqrt(4X). For simplicity use integer t and an interval of integer starts of length X. Then

    B_trunc(n,k)/k ≤ log(4X)/t · Σ_(t<p≤Y) A_p(n).

An individual square hit has at most O(Xt/p²) starts, by counting marked multiples, including when p² is comparable with X. A pair of distinct prime squares with marked offsets contributes at most O(t²[X/(p²s²)+1]) starts: each of O(t²) offset pairs is one CRT residue class. These estimates keep the assigned physical sites; they do not assume independence. Chebyshev gives Σ_(p>t) p^(-2)≪1/(t log t). Expanding the square consequently gives

    Σ_n sup_(t≤k<2t) (B_trunc(n,k)/k)²
      ≪ (log X)^2 · [X/(t² log t) + π(Y)^2].

For Y comparable to t this bounds exact-square and higher powers together, uniformly for every width in the band. If t is a fixed power of X and Y=O(t) with t⁴≪X up to logarithms, this is O(X log X/t² + t²), and the first term dominates in the strict t<X^(1/4) power range. Markov then controls large loss within the near-threshold square band, which is where the single-square lower density is known.

For the advertised all-prime inequality, avoid the accumulated CRT +1 term by a weighted point inequality. In the marked block at scale t the total repeated log mass is at most 2t log(4X). The first-moment argument gives O(X/t) for its normalized total. This immediately gives O(X log X/t) for the scale second moment, and summing scales yields O(X log X/K), which is at most O(X) for K≥log X. For K<log X, the same bound is O(X(log X)^2/K²). This proves the stated all-prime formula. The stronger truncated result isolates where a second-moment proof can actually improve the first-moment exceptional set, and the untruncated shortcut is included only for comparison.

This concerns repeated prime mass on blocks and does not resolve Erdős #935.
