# The shared-row bank has a joint cap phase and a sharp excess exponent

Combine the [exact shared-row law](https://github.com/eliottcassidy2000/math/blob/f39fb78a4fe95abbd3e27987a7ce9d6b4aaa9a11/research/principal-unit-reciprocal-shared-row-bank-exact-law.md) with [Euler's exact cap law](https://github.com/eliottcassidy2000/math/blob/688825ec07e53c9fce2ad68a4f7e27d53379524a/research/principal-unit-shared-row-cap-budget.md). Keep p,a fixed. Put C=2p^(−a−1), c=1−1/p. As in Euler's note, A_r(j)=E[p^(−H_r) 1_{H_r≤j}], H_r=v(u)+v(p^r X−u) for Haar u and a fixed unit X, and A_r=A_r(infinity).

Take N=floor(t p^n), B=3a+1+n+s, with 1≤t≤p and integer s held fixed as n→∞. If F_N(B) is all-fail probability in the shared-row bank, then
    N F_N(B) → L_s(t)
    L_s(t)=3c² t sum_{r≥0,h∈Z} p^(−2r−h)
              exp[−Ct p^(−h) A_r(s−r−h)].
The infinite-cap limit L(t) replaces A_r(s−r−h) by A_r. **The excess L_s(t)−L(t) is Θ_(p,a)(p^(−5s/3)) for s≥1, uniformly in t.** This is loss relative to the unbounded-cap answer, not the order of the answer itself. It is an iterated scaling statement: n grows first, then s.

## Joint limit

For positive blind depth d, use the exact row mass 3c² p^(−2r−d), the conditional chance C p^(−d) A_r(B−3a−1−r−d), and substitute h=d−n. If r≤s−h−1 then every truncated sum is uniformly bounded below (take H_r=0, or H_0=1 at p=2), so the negative h tail is dominated by p^(−h) exp(−const p^(−h)). On the complement r≥s−h, summing over r bounds the negative h tail by const_s p^h. The positive h tail is geometric. The depth-zero terms vanish after multiplying by N: for r≤n+s−1 there is exponential decay, and the rest have total weight O(p^(−2n)). This proves the limit by dominated convergence.

## Excess exponent

First the mixed weighted tail satisfies
    T(K) = sum_{r≥0} p^(−2r) (A_r−A_r(K−r))
         ≍ p^(−5K/3), K≥0.
To see this, low branches with v(u)=k<r have H_r=2k and weighted mass c p^(−3k). In the r-sum their terms are p^(−2r−3k) with r+2k>K. Write r=k+l, l≥1. Then 3k+l>K, and summing k gives O(p^(−5K/3) p^(−l/3)), also when l>K. On the high branch write u=p^r v so H_r=2r+m, where m=v(v)+v(X−v). The weighted contribution with the r-mass is O(p^(−5r−2m)), and 3r+m>K. Summing r gives O(p^(−5K/3) p^(−m/3)), including m>K. For a matching lower bound use m=1, which has positive mass at every prime, at the least nonnegative r with 3r+1>K.

For h≤s and r≤s−h−1, take the difference of the two exponentials in L_s and L. Both rates are bounded below by a constant times p^(−h), and the mean value bound gives an upper contribution O(p^(−2h) exp(−const p^(−h)) T(s−h)) after summing r. The h-sum is O(p^(−5s/3)); at positive h it has geometric ratio p^(−1/3), and at negative h there is exponential suppression. For h≤s and r≥s−h, use just min(1,const p^(−h)) as the bound on the exponential difference. Summing r gives O((1+s)p^(−2s)). The h>s tail is O(p^(−2s)) by the same difference bound and summing r freely. For the lower bound use only h=0, where the difference is bounded below by a constant times A_r−A_r(s−r). Then T(s) gives the claimed exponent. No assumption of independence of shared row states is used.

The 5/3 is a shared precision slope: on the high branch each extra level of r costs five powers of p in weighted mass and moves the cutoff three levels. The low branch reaches that same slope at k≈r. This is the bank analogue of the single-minor [three-phase depth tail](https://github.com/eliottcassidy2000/math/blob/a834b8615c6d115e57c6c0346cb2290ebf2736c8/research/principal-unit-reciprocal-first-cap-generating-function.md), not a new global arithmetic estimate. Archive routes: [discrete cut and shared mass](https://github.com/eliottcassidy2000/abstract-structures/blob/main/cards/kaczynski-observation-gluing-atlas.md), [levelwise ranks vs lift memory](https://github.com/eliottcassidy2000/abstract-structures/blob/main/atlas/2026-12-12-shannon-marked-reads-and-common-witnesses.md), [valuation shells and unit pivots](https://github.com/eliottcassidy2000/abstract-structures/blob/main/atlas/hardy-cross-session-index.md).
