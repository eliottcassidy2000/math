# The exact Hausdorff gauge of mixed fold difference sets

Let \(K\) be the normalized reflected half-difference set of any itinerary of the base-eight two-, four-, and six-branch fold blocks. Let \(N_n\) count *distinct* signed prefix sums through depth \(n\), on grid \(r_n=8^{-n}\), as in the [mixed dimension theorem](https://github.com/eliottcassidy2000/math/commit/f934f38447fed7923cc10f485c9ae3252751c632). Define the continuous gauge \(h\) by \(h(r_n)=1/N_n\), interpolating monotonically between these scales. There is a probability measure \(\mu\) supported on \(K\) with absolute constants \(c,C>0\) such that
\[
c\,h(r)\le \mu([x-r,x+r])\le C\,h(r)
\qquad(x\in K,\ 0<r\le1).
\]
In particular \(0<\mathcal H^h(K)<\infty\). More generally, for any nondecreasing Hausdorff gauge \(f\) tending to zero,
\[
\mathcal H^f(K)\asymp \liminf_{n\to\infty}N_n f(8^{-n}),
\]
with absolute comparison constants, interpreting zero and infinity literally. This includes full-dimensional measure-zero itineraries: the actual carry count supplies a finer gauge than the dimension.

## Why the natural probability is regular in both directions

Take a weak subsequential limit of the uniform measures \(\mu_m\) on *distinct* prefix sums at level \(m\). Every prefix center has a completion in \(K\) within \(r_m\), so the limit is supported there. Split at level \(n\le m\), writing the finite sumset as \(A+B\), with \(|A|=N_n\), \(A\) on the \(r_n\)-grid and \(B\subseteq[-r_n,r_n]\). A point has at most three possible coarse addresses, since the tail interval has length \(2r_n\). Thus
\[
N_n|B|/3\le |A+B|\le N_n|B|.
\]
An interval of length \(O(r_n)\) receives sums from only boundedly many coarse centers; even counting each tail separately gives mass \(O(1/N_n)\). This passes to the limit using an open interval enlarged by a fixed factor.

For the lower bound fix any particular expansion of \(x\in K\) and take its coarse address \(a\). **All** \(|B|\) distinct points of \(a+B\) lie in the closed ball of radius \(2r_n\) about \(x\): both \(x-a\) and every finite tail have magnitude at most \(r_n\). Since the entire finite sumset has size at most \(N_n|B|\), this one cylinder has mass at least \(1/N_n\), even if it overlaps other cylinders. The closed-ball bound passes to the weak limit. This is the additional uniform lower estimate beyond the dimension proof; it requires one actual completion address, not uniqueness of addresses.

Each step multiplies \(N_n\) by at least one and at most the maximal alphabet size \(D\) (an absolute constant). Growth to infinity follows, for example, by using the digits \(0,\pm7\) common to all alphabets, whose finite base-eight words are distinct. Moving between radius \(r\), a neighboring \(r_n\), and also the factor-two ball enlargement therefore changes the gauge at most by an absolute factor. This proves the asserted ball bounds.

## Any gauge, even if it is not doubling

For the upper bound at scale \(r_n\), cover using \(N_{n+1}\) completed-cylinder intervals of diameter at most \(2r_{n+1}<r_n\). Their total \(f\)-cost is at most \(D N_n f(r_n)\). Take a liminf. For the lower bound, suppose \(\lambda<\liminf N_n f(r_n)\) is positive. For any sufficiently small covering set of diameter \(d\), choose \(n\) with \(r_{n+1}<d\le r_n\). By the upper ball bound its \(\mu\)-mass is at most a constant times \(1/N_n\). But \(f(d)\ge f(r_{n+1})\ge\lambda/N_{n+1}\ge\lambda/(DN_n)\). The mass distribution argument gives \(\mathcal H^f(K)\gg\lambda\). Let \(\lambda\) approach the liminf (or diverge if it is infinite). No doubling requirement on \(f\) is used.

This follows the carry bookkeeping of the [full dimension spectrum](https://github.com/eliottcassidy2000/math/commit/45583336d56e9a734eb05a49995240f8a8aca5a8), the distinction between a reachable band and arbitrary entrances in [the backward fold capacity](https://github.com/eliottcassidy2000/math/commit/1b70d540953bf1093d83df9dc5941e3c9c5b13b1), and the exact cut-level mass idea of [ordered block-shape inverses](universal-algebraic-scalene-placement-block-inverse.md). It applies to the supplied fold blocks, not to actual prime-gap occurrence.
