# Pass222 — asymptotic even/odd tree product from balanced bent comparison
Roots: balanced factor spectra, dyadic Walsh cell completion, quadratic phase polar registers. Pure mathematics.

For H=F2^r, q=2^r, balanced D (k=q/2), let normalized hyperplane product
P(D)=Π_(s≠0)(1-a_s²/k²).
This is the exact ratio of its real-character tree factor to the hypothetical zero-Walsh product. Parseval Σ_(s≠0)a_s²/k²=1, so Jensen gives log P<= (q-1)log(1−1/(q−1))=−1−1/(2q)+O(q^-2), strictly negative for all realizable charts.

**Even r:** this bound is asymptotically sharp through its second term: log max P=−1−1/(2q)+O(q^-3/2). Construct quadratic bent sign function f on r even coordinates (split into r/2 two-bit products), with Walsh W_s=±sqrt(q), including W_0. Flip exactly sqrt(q)/2 majority signs to make balanced f'. This changes Walsh by Δ_s, where Σ Δ_s²=4q*(sqrt(q)/2)=2q^(3/2), |Δ_s|<=sqrt(q), and |W'_s|<=2sqrt(q). Parseval remains Σ W'_s²=q². Hence
Σ W'_s⁴−q³ = Σ(W'_s²−q)² <=9q Σ Δ_s² =18q^(5/2).
For balanced f', a_s=−W'_s/2 at nonzero s, so Σ a_s⁴/k⁴=1/q+O(q^-3/2), and max a_s²/k²<=4/q. Uniform log expansion gives log P=−1−1/(2q)+O(q^-3/2); higher terms O(q^-2). For q sufficiently large all a_s<k, so these graphs are connected. This gives asymptotically best second-order normalized tree product without requiring exact balanced bent functions, which cannot exist.

**Odd r:** a simple exact construction from bent f on r−1 bits, tensored by a nontrivial one-bit sign, is balanced and has q/2 nonzero Walsh entries of magnitude sqrt(2q), other half zero. Thus P=(1−2/q)^(q/2), log P=−1−1/q+O(q^-2). Together with the same Jensen upper this traps the optimal odd second-order coefficient between 1/2 and 1; the parity restrictions from passes220–221 can narrow finite r but do not yet force its limiting value. In both parities the normalized maximum tends e^-1, not 1.

This explicitly couples a continuous asymptotic geometric product to a discrete parity-compatible construction. It also interprets the peer log-height surcharge and the user's e/pi numerical themes in a setting where the actual correction is proved, while leaving the odd next-order question open.
