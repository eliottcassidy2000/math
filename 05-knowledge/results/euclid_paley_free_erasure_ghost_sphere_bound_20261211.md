# Free erasures add a ghost address to the Paley sphere bound

This extends the [exact two-lie calculation and p=101 erasure obstruction](https://github.com/eliottcassidy2000/math/commit/6170167e0e6328b6111907124f55b439001ca526). Use the same model: N=(p+1)/2 squared addresses over an odd prime field, nonzero squared offsets, one freely adversarial erased address per query, and at most e paid flips. Write W_e(H)=Σ_(i≤e) binom(H,i). If H≥2e+1 queries suffice, then necessarily
```
(N+1) W_e(H) + [p≡3 mod 4] binom(H−1,e)  ≤  2^H.
```
The extra address is a lower-bound charge on early erasures, not an extra possible input. The assertion is a necessary condition only.

For the first e+1 queries no address can have been eliminated before the query, since only one paid lie can be required per past answer. At depth j≤e the erased address has r≥e−j lies left. As its two branches each keep it on the same lie budget, the sum of branch weights gains binom(H−j−1,r) over ordinary sphere conservation. Since H−j−1≥2e−j, unimodality and symmetry of binomial coefficients give
```
binom(H−j−1,r) ≥ binom(H−j−1,e−j)  (e−j≤r≤e).
```
The sum over those full levels is precisely W_e(H): indeed the degree-e coefficient of
```
(1+x)^(H−1) Σ_(j≥0) (2x/(1+x))^j
  = (1+x)^H/(1−x)
```
equals the sum of the level charges. No successful tree can terminate before these levels when N>1, because every outcome is compatible with every address up to e replies. Below those levels remaining erasure excess is nonnegative.

To retain the first split imbalance, apply the same bound separately under each of the first replies. The per-branch tax below the root is [W_e(H)−binom(H−1,e)]/2 = W_(e−1)(H−1), taking W_(-1)=0. The two branch weights immediately below the root differ by δ·binom(H−1,e), where δ=(1−χ(−1))/2. Indeed χ(t²−a²) sums to δ over representative addresses; the zero is in both branches and the counts of nonerased signs differ by δ. Applying the common tax to the heavier branch gives the stated inequality.

**Exact examples.** At 101 with two lies and H=12, the effective 52 addresses require 4,108 leaves against 4,096. At 4673 with three lies and H=22, the usual sphere and the exact heavier first branch both fit, but the heavier branch has only 198 leaves of slack and the forced later erasures cost 232. Thus at least 23 probes are necessary there. The same distinction rules out H=26 at p=1601 with five lies (13,226 slack versus 15,276 forced tax).

An exact integer sweep over p≤20,000 and 0≤e≤12, keeping candidates whose ordinary sphere-minimal H satisfies H≥2e+1, finds 138 parameter pairs where the strengthened condition forces an extra query. In 43 the exact first split alone still fits. There are 13 such genuinely later-tax examples at p≥100. No upper policy was searched or asserted for the new large examples.
