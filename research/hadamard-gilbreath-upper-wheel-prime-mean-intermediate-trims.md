# Prime averaging fills the intermediate-trim gap

Combine the [exact small-displacement subtraction](https://github.com/eliottcassidy2000/math/blob/3a65117a93532a777fe5005f86787fa12be27e1e/research/euler-gilbreath-upper-wheel-large-trim-pointwise.md) with the [prime mean for polylogarithmic trims](https://github.com/eliottcassidy2000/math/blob/6196bc1b92954dfadfeebba6785b0de492aa2f05/research/hadamard-gilbreath-upper-wheel-prime-restricted-mean.md). The new step swaps the shift sum and divisor sum *before* estimating the error.

Fix either prime lane, and average \(B_e(r)\) over primes \(X<p\le2X\) in that lane. Uniformly for \(1\le e\le X/20\),
\[
 \operatorname{avg}_p B_e(r)
 =e\log(X/e)+O((e+1)\log\log X+\log^2 X).
\]
Consequently the asymptotic \(e\log(X/e)\) holds in the prime mean throughout \(1\ll e\le X^{1-\delta}\) for every fixed \(\delta>0\), using the prior polylogarithmic theorem for \(e\le(\log X)^2\). In particular the factor \(1-\alpha\) for \(e=X^\alpha\) holds in the mean for **every** fixed \(0<\alpha<1\), not just above the square-root scale.

## Derivation

The ledger is \(m=e+O(1)\) terms \(\tau((p-a)/6)\), with \(a\) in one fixed step-six interval of length \(O(e)\), together with the correction \(-e\log e+O(e)\). The prime lane is \(p\equiv a\bmod6\). All \(p\) in the average exceed \(|a|\). The divisor hyperbola counts twice the number of \(d\mid(p-a)/6\) with \(d\le\sqrt{(p-a)/6}\), except for \(O(\sqrt X)\) squares per shift. Set \(D=\sqrt X/(\log X)^M\) with \(M\) a sufficiently large fixed constant. All \(d\le D\) lie below the square-root cutoff throughout the selected prime interval. Larger \(d\) contribute \(O(\log\log X)\) per shift after dividing by the number of primes in the lane, by Brun–Titchmarsh and the reciprocal-totient interval estimate. Bombieri–Vinogradov handles the small \(d\) simultaneously in the maximum over residues. Dividing the resulting main term by the prime lane count gives
\[
 4\sum_{d\le D}\frac{\#\{a:(a,d)=1\}}{\varphi(6d)}
\]
up to an error acceptable here; the factor 4 is the hyperbola factor 2 and the lane density \(1/2\). Use the same fixed-shift [Bombieri–Vinogradov/Brun–Titchmarsh treatment](https://www.csun.edu/~sungjin/TitchmarshDivisorProblem.pdf) as in the linked prime mean. For the tail one may ignore the coprimality in the upper bound; a non-coprime shift contributes no primes since \(p>|a|\).

Inclusion–exclusion along the step-six interval gives
\[
 \#\{a:(a,d)=1\}
 =m\prod_{\substack{\ell\mid d\\\ell>3}}(1-1/\ell)+O(2^{\omega(d)}).
\]
The divisor density cancels the *individual* totient factor, not merely its Euler product: the summand's main term is \(m/(2d)\). The errors sum to \(O(\log^2 X)\). Indeed
\(1/\varphi(d)=d^{-1}\sum_{k\mid d}\mu^2(k)/\varphi(k)\) and
\(2^{\omega(kl)}\le2^{\omega(k)}2^{\omega(l)}\); the outer sum
\(\sum_k\mu^2(k)2^{\omega(k)}/(k\varphi(k))\) converges, while
\(\sum_{l\le X}2^{\omega(l)}/l\le\sum_{l\le X}\tau(l)/l=O(\log^2 X)\).
The main term is therefore \(2m\log D=m\log X+O((e+1)\log\log X)\). Subtract the exact small-displacement correction. For slowly growing trims use the prior theorem as stated (or difference its sums to pass to the dyadic prime interval); there \(\log e=o(\log X)\).

This is a transition law for the mean on actual prime **wheel moduli**. It neither supplies a pointwise estimate below the square-root trim nor produces consecutive-prime selector windows.
