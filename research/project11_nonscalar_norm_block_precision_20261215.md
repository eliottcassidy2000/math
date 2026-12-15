# Beyond repeated scalars: the entire norm report has an exact blockwise precision law

## Source and shared-layout boundary

In [P.M78287:219–249](https://github.com/Deicyde/alpoge-dec14/blob/e4d4ff2f8631c051f6ddfc27bb8e47996bd4ff92/Arithmetic/project-11/src/P/M78287.lean#L219-L249) the box norm is a determinant of the multiplication matrix in the selected quotient basis. The Lean argument takes its determinant, not the full characteristic tuple. [Kaczynski's scalar model](https://github.com/eliottcassidy2000/absolute-shtuka/blob/224b97d988ea6fe80db0feb5969bf7dc36447b3a/sources/project11-box-norm-repeat-multiplicity-exterior-precision.md) isolates the precision loss when the whole matrix is scalar. Below the base blocks can have arbitrary monic characteristic polynomials. [Littlewood's fixed-layout trace](https://github.com/eliottcassidy2000/math/blob/7b0d51e1b06e9cb8048c9d04199259c364b26f09/research/project11_preliminary_prime_scope_and_shrink_margin_20261215.md) fixes p,W,ζ,σ,X before varying compatible lifts, but does not by itself say the norm on that layout splits into pairwise-residually-coprime blocks. That is the extra hypothesis to test; this note does not infer it, or a comparison between primes.

## Power law for actual coefficient reports

Let R be any unramified p-adic DVR. Let v(F) mean the minimum valuation of a coefficient, with v(0)=∞. Let F,G be monic polynomials of the same degree, m≥1 and s=v(F−G). Then
    v(F^m−G^m) = 0          if s=0,
                   s+v_p(m) if 1≤s<∞.
The equal case is immediate. At s=0, taking a power on monic polynomials over the residue-field polynomial UFD is injective, so the reports differ already modulo p. For the positive separation case write F=G+p^s H with H nonzero mod p and deg H<deg G. Raising first to a p-prime-to-m exponent does not change s: the normalized leading error is a unit multiple of G^(u−1) H modulo p. At a p-th power, the first binomial term has order s+1; all other terms have strictly larger order except possibly p=2, s=1. In that case the leading error modulo two is H(G+H). It is nonzero since G is monic and H has smaller degree. Applying this p-th-step argument repeatedly gives the formula, including the dyadic first digit without a unit logarithm.

## Splitting and non-splitting of precision costs

Fix a marked decomposition into monic blocks F_i and G_i with the same reductions f_i across the two inputs. Assume the f_i for distinct i are pairwise coprime; the F_i can themselves have internal collisions. Allow separate fixed positive multiplicities m_i. Put s_i=v(F_i−G_i), t_i=v_p(m_i). Then the exact entire characteristic-polynomial distance is
    v(Π_i F_i^m_i − Π_i G_i^m_i) = min_i(s_i+t_i).
At the first nonzero digit of the difference, the coefficient polynomial is Σ_i H_i Π_(j≠i) f_j^(m_j), with H_i zero for indices above that digit, otherwise nonzero and of degree below deg(f_i^(m_i)). Reducing modulo f_i^(m_i) isolates the i-th summand with a unit cofactor. Thus the leading differences cannot cancel across the labeled residual blocks. This is the direct infinitesimal proof of the needed Hensel uniqueness. At report precision n a full block therefore survives through precision max(1,n−t_i) within a fixed residue decomposition. The plateau at one is the named residue already given, not a guarantee that unmarked factors can be labeled from the final norm.

**An internal collision still spends precision.** For two odd-p roots u±h and u′±h′ the report blocks are (X−u)²−h² and (X−u′)²−h′². Their distance is
    min(v(u−u′), v(h−h′)+v(h+h′)).
This follows from the linear coefficient (2 is a unit) and the constant coefficient after subtracting the center difference. For same center and nonzero separations, let k=min(v(h),v(h′)) and let d=max(v(h−h′),v(h+h′)), the best unlabeled root match. Then the report distance is k+d: at an odd prime at least one of the two differences has valuation exactly k. Repeating the block m times adds v_p(m) if its original report distance is positive. Thus a residual collision and multiplicity can charge two different losses. Example at p=3: h=3, h′=12 yields k=1,d=2, the squared separation changes by −135 of valuation 3, and a triple repeat shifts the first report differences to valuation 4. A coefficientwise separation argument on a fixed layout must therefore first check that the supposed blocks really are coprime in the residue ring. The same-layout quantifier alone cannot do that job.

This is a conditional reading discipline for a proposed layout and norm read, not a spectral factorization of the released matrix or a new ABC estimate.

[Replay](./project11_nonscalar_norm_block_replay_20261215.js).
