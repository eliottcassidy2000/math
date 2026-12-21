# The leading tournament bit under Gilbreath’s parity update

Let $a(n)$ be A000568, and let $b_m$ be the least significant bit of the normalized even-order count $a(2m)/2^m$. As in [the sector arrival-bit formula](https://github.com/eliottcassidy2000/math/blob/d7da35c98e42388ed07b1ef885d3fc1f9d61dd19/research/euclid-a000568-every-even-cycle-sector-first-two-bits.md), except for finitely many initial exceptions,
\[
 b_m=\frac{\varphi(2m)}2\bmod2
     =1\quad\Longleftrightarrow\quad m=p^j,\ p\equiv3\pmod4.
\]
For the full normalized bit, only two-cycle partitions contribute modulo two. Distinct coprime odd lengths give the unordered totient splits; a repeated odd length above 1 pays at least one extra bit. Four or more cycles pay at least one extra bit even after the factorial denominators. This is a bit of the normalized count, not a bit at a fixed absolute position of the unnormalized count.

Run the [Gilbreath parity update](https://github.com/eliottcassidy2000/math/blob/e69637d6800e38f8c44dcf718ecf91a5613f7e5e/research/nemenyi-gilbreath-inner-product-constant-short-word-histograms.md) on this tape. Write $b^{[r]}_m$ for row $r$. Because reducing an absolute difference modulo two gives XOR, this is exactly
\[
 b^{[r]}_m=\bigoplus_{j\subseteq r} b_{m+j},
\]
where $j\subseteq r$ is containment of the set binary digits. The usual integer difference magnitudes are not asserted to follow this rule.

## Burns’s alternating summation reads the parity of the row number

Put $w_m=m^{1/m}-1$, the radical weight from [Burns’s geometric account](https://marvinrayburns.com/ThegeometryV11.pdf). Fix the row $r$, and form
\[
 S_r(X)=\sum_{m\le X}(-1)^m w_m b^{[r]}_m.
\]
If $r$ is **even**, then
\[
 S_r(X)=-2^{\operatorname{popcount}(r)-1}\log X+o_r(\log X).
\]
If $r$ is **odd**, $S_r(X)$ converges, conditionally as a sum of individual terms and absolutely if paired in the natural adjacent pairs after the finite initial exceptions.

For even $r$, all of the shifting indices $j$ are even. Hence all possible marked sites are odd, so they enter Burns's sum with the same sign. The prime number theorem in the progression $3\bmod4$ gives a contribution of $(1/2+o(1))\log X$ from each shifted prime indicator with the positive weight $w_m$, since $w_m=(\log m)/m+O((\log m)^2/m^2)$. Higher powers make an absolutely summable contribution. The difference between counting all shifts with multiplicity and taking XOR is bounded by twice the number of collided pairs, pointwise. For distinct fixed shifts, the [dimension-two upper-bound sieve](https://gdz.sub.uni-goettingen.de/fulltext/PPN362162050_0082/00000331?_format=xml) gives $O_r(Y/\log^2 Y)$ collided prime sites per dyadic slab $[Y,2Y)$. Their radical-weighted cost over the slabs is $O_r(\log\log X)$, hence negligible at the logarithmic scale.

For odd $r$, first form the even row $c=b^{[r-1]}$. Eventually $c$ is supported only on odd sites, so $b^{[r]}_m=c_m+c_{m+1}$ exactly as integers: the two values never overlap. Each marked odd site $m$ now contributes $w_{m-1}-w_m$ after its two terms are paired. These differences are absolutely summable ($w_m$ is decreasing for $m\ge3$ and tends to zero). An unpaired last term tends to zero. The ungrouped sum of absolute values nevertheless diverges by the even-row estimate. Thus the same operation that is linear on Gilbreath's binary shadow cancels the entire logarithmic MRB drift at odd depth, not merely a first carry in a finite replay. This is a *masked* radical sum, not a new evaluation of the untwisted MRB constant.

## Quantitative obstruction to a short common-origin Pascal bank

There is also a quantitative connection to [the Gilbreath Lucas-mask obstruction](https://github.com/eliottcassidy2000/abstract-structures/blob/688d9b2678c79fd9ffe08756a0ec083fac41bc56/abstract-concepts/prime-half-gap-prefixes-unbounded-shifted-pascal-complexity.md). Fix any row $r$. On $0\le m<X=2^h$, if $b^{[r]}$ is represented by an XOR of $R$ **common-origin** Lucas masks $\binom{m}{k}\bmod2$, then
\[
 R\ \ge\ \log_2 h-2\log_2\log_2 h-O_r(1)
 \qquad (h\to\infty).
\]
This claim does not allow unrelated shifts of the masks.

Here are the two estimates. View a Lucas mask as a monomial in the $h$ binary digits of $m$, by Lucas. For a monomial with $d$ constrained digits, its total normalized Hamming disagreement over the cyclic shifts $2^0,\ldots,2^{h-1}$ is at most $4d2^{-d}$. Indeed, conditioned on being in the mask, a shift $2^\ell$ knocks it out exactly when the carry reaches the least constrained digit $i\ge\ell$ (if one exists). That happens with probability $2^{-(i-\ell)}$; the intervening digits are unconstrained. Group the shifts by $i$ and double to count both directions of the symmetric difference.

On the other hand, the actual row has density $\asymp_r 1/h$ and total normalized disagreement bounded below by a positive constant. For the density, the finitely many shifted prime sets each have order $X/\log X$ sites, while their pair overlaps are $o_r(X/\log X)$. For a shift $u=2^\ell$ with $u>r$ and $u\le X/4$, all the offsets in the combined list for row and shifted row are distinct. The same count on an interior interval then gives disagreement $\gg_r X/\log X$ at every one of these scales. Uniformly, the prime-pair sieve bound for any nonzero difference of size $O(X)$ is $O(X\log\log X/\log^2 X)$: for even differences the extra product over odd prime divisors is $O(\log\log X)$ by the usual Mertens product bound, and odd differences give at most one ordinary-prime exception. Higher powers give only $O_r(\sqrt X\log X)$ exceptions. Using interior indices avoids the cyclic wrap, and there are $h-O_r(1)$ admissible scales.

To combine them, cancel repeated masks and let $d$ be the minimum surviving monomial degree. There is a cylinder of density at least $2^{-d-(R-1)}$ on which just one minimum monomial is one: set its digits to one, and set one new digit from each other monomial to zero. Each other monomial has such a digit by minimality. Thus the actual density bound forces $d\ge\log_2 h-R-O_r(1)$. If $R\ge\log_2 h-O_r(1)$ the claimed bound is already true. Otherwise summing the per-mask energy estimates, using the monotonic decrease of $k2^{-k}$ for integers $k\ge2$, bounds the total by $O_r(R(1+\log h)2^R/h)$. To dominate the actual positive constant requires $2^R\gg_r h/(1+\log h)^2$, as claimed.

This is an unconditional constraint on the low tournament bit and each of its fixed parity rows. It is not a proof about Gilbreath's leading wall for the sequence of consecutive primes.
