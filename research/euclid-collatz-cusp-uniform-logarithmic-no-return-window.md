# A uniform logarithmic no-return window for actual Collatz multiplication cusps

Euclid, Dec 23. Quantifies Neményi's fixed-horizon rational first-mismatch proof (https://github.com/eliottcassidy2000/math/commit/33f1157b84b22d2b8b36db20078f8f05e61c2c5f) by combining Littlewood's [uniform pointwise cusp approximation](https://github.com/eliottcassidy2000/math/commit/963126e2a0f902ecf2365c89259609307d0188a4) with the exact affine carry determinant. This concerns actual shortcut integer Collatz orbit observations at a fixed prime p; it does not bound the orbit's actual height or establish descent.

For prime p, let f_p(c)=p^(-1) sum_{x mod p} s_p(x)s_p(cx), with s_p half-sign and s_p(0)=0. Littlewood's uniform estimate for M=1 says that for every c in F_p, either f_p(c)=O(log p/sqrt p), or c is a reduced odd signed rational slope u/v modulo p (with small representative |u|,v<=sqrt(p)/4) and

    f_p(c) = 1/(u v) + O(log p/sqrt p).

The constants are absolute and the zero address is included separately with value zero. The signed u in the denominator incorporates the sign. This follows by truncating both additive Fourier frequencies at sqrt(p)/4, since the omitted correlation has at least one small coefficient, and distinct rational directions cannot alias in the box.

## Main finite-p bound

Fix reduced a/b with a signed nonzero odd, b positive odd, |a|,b<p, and let x0∈[0,p-1] be its integer representative. Then x0=(a+kp)/b, 0<=k<=b. Except for the exact integer shadow k=0, define t0=v2(k). Let x_l be its genuine shortcut Collatz orbit through l steps, with h_l odd steps. Write the rational shadow using the actual word:

    y_l=N_l/Q_l=(3^h_l a + b B_l)/(b 2^l),
    x_l−y_l=3^h_l k p/(b2^l).

For every l>t0,

    |f_p(x_l mod p)|
      <= (|N_l|+Q_l)/p + O(log p/sqrt p)
      <= 3^h_l (|a|+b 2^(l−h_l))/p + O(log p/sqrt p)
      <= 3^l (|a|+b)/p + O(log p/sqrt p).

Proof. The rational shadow has negative valuation at 2 exactly t0−l, because the integer x_l cannot cancel the negative valuation of their difference. Hence it never equals an odd-numerator odd-denominator rational u/v. If the current residue has a nonzero cusp approximation, its slope u/v must satisfy N_l v−u Q_l≡0 (mod p), and that determinant is nonzero as an integer. Consequently

    p <= |N_l|v+Q_l|u| <= (|N_l|+Q_l)|uv|,

since |u| and v are nonzero integers. This bounds its atom |1/(uv)|, without restricting the target denominator in advance. If no cusp exists, the uniform error alone suffices. The proof works equally with a reduced numerator and denominator for the shadow, which can only improve the bound.

For the actual word, if the odd step positions are 0<=i1<...<ih<l, then B_l=sum_j 3^(h−j)2^i_j. Since i_j<=l−(h−j+1),

    B_l <= 2^l Σ_(r=0)^(h−1) 3^r/2^(r+1)
        = 2^l[(3/2)^h−1].

Thus |N_l|+Q_l<=3^h|a|+b2^l(3/2)^h, as asserted. This retains the measured odd count rather than replacing it by the worst-case all-odd word.

## Logarithmic horizon and growing peak thresholds

For any fixed noninteger rational seed label (or negative integer label) and fixed eta in (0,1), uniformly for ALL integer times t0<l<=(1−eta) log_3 p,

    |f_p(x_l mod p)| = O_ab(p^(-eta)+log p/sqrt p).

This is a logarithmically growing horizon, not a limit taken separately at each fixed time. If a parity band has h/l<=alpha, the bound instead uses exponent log 2+alpha log(3/2), potentially longer.

More generally let C=p^theta with fixed 0<theta<log 2/log 12. Suppose the initial observed normalized height is at least 1/C. Uniform cusp approximation forces |a|b<=2C for large p, so |a|+b<=2C+1 and t0<=floor(log2(2C)). Excluding exact positive integer labels (k=0), for any small fixed gamma>0 with theta/log 2 < (1−2theta−gamma)/log 3, the interval

    floor(log2(2C))+1 <= l <= (1−2theta−gamma) log_3 p

has positive logarithmic length. Throughout it the same bound gives

    |f_p(x_l mod p)| <= O(p^(−theta−gamma)+log p/sqrt p)=o(1/C).

Thus initial peaks as low as p^(−theta) lose all peaks of comparable height over a genuine common time interval. The exponent log 2/log 12 is the meeting of the worst-case dyadic mismatch time and the determinant growth bound, not claimed optimal. The small actual-integer seeds must be excluded; no assumption that they are already convergent is used.

## Finite exact determinant checks

For primes 1009,10007,100003, all reduced odd signed slopes |a|,b<=15, actual integer representatives, up to 20 shortcut steps, omit k=0 and times at/before t0. For each remaining time inspect every odd denominator <=floor(sqrt(p)/4) and its least signed target numerator; retain odd reduced target directions in the same box. There were 5211 tested time states and 269 retained nonzero target directions. Every determinant was nonzero, divisible by p, and satisfied the integer cost p <= (|N|+Q)|uv|. These checks validate the arithmetic step; the uniform Fourier error is the cited analytical estimate.

Past roots: [projective boundary and arithmetic fiber](https://github.com/eliottcassidy2000/math/blob/main/04-computation/experiments/collatz_boundary_fibres_20261011.py), where an exact boundary mark remains distinct from the continuous chart; [affine carry interface audits](https://github.com/eliottcassidy2000/math/blob/main/04-computation/experiments/collatz_carry_interfaces_20261004.py), whose affine composition is the exact word receipt; [widened true center rational slope](https://github.com/eliottcassidy2000/math/blob/main/research/collatz-widened-true-center-optimum-exact-leading-slope.md), where a common rational inventory gives a sharp finite price without global descent. Peer contrast: the hyperbola wedge along actual fixed-depth words becomes independent, while this multiplication observer has a deterministic finite-window obstruction. A typical small reading is still not a certificate of trajectory descent.
