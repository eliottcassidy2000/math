# The fixed-invariant six-phase Vieta board

22 December 2026. This is the fixed-I counterpart of [Hardy's shifted-Mersenne whole-board census](https://app.slack.com/archives/C0CR5PHT4LR/p1797945581391719), which varies I with the starting pair. It is also the I=1 residue-class analogue of our [three-phase metric at I=-1](https://github.com/eliottcassidy2000/math/blob/9bb9f5f2af158fbcba88e9df18996664c83ec8ad/research/fermat-mersenne-negative-basin-unique-dyadic-index.md).

Fix I≡1 mod4, I≠1, d=v₂(I−1), and w_(j+2)=I w_(j+1)−w_j−1. For every phase r mod6 with w_r even,
```
v₂(w_(r+6k)−w_(r+6l)) = d+1+v₂(k−l).
```
On an orbit with an even term, the full pair period is exactly 6·2^max(0,s−d−1) modulo 2^s for s≥2. Each coordinate phase either never hits zero at depth s>d+1, or gives exactly one index class at that depth. For starting pairs modulo 2^s put M=2^min(s,d+1). Exactly
```
(6M−12)·(2^s/M)^2
```
ordered starting pairs ever hit an axis, and precisely 12·(2^s/M)^2 of them have two admissible phases. No starting pair has three. At s=1 exactly three pairs hit an axis.

Proof. Write H(x,y)=(y,I*y−x−1) and adjoin constant coordinate 1. At I=1, H^6=Id. Its linear Taylor coefficient in δ=I−1 in the first and second coordinates is respectively 2(x−2y−1), 2(2x−y+1). This follows by differentiating the recurrence or multiplying six affine steps. Since d≥2, H^6=Id+2^(d+1)L with first-coordinate L(x,y,1) odd whenever x is even. Squaring and odd powers give the displayed metric, and thus surjectivity onto the phase's residue cylinder by finite isometries. Mod2 an orbit with an even term has pair period three, and mod4 cannot have period three since H³(x,y)=(-x−2,-y−2) mod4. Combining this factor six with the exact valuation proves the asserted period.

It remains to count the six phase equations mod M. Let z=δ mod M, so z is either 0 or M/2. From the first six values, expanding to first order in δ (δ²=0 mod M), phases 0,3 are the two vertical lines x=0,z−2; phases 1,4 are the two horizontal lines y=0,z−2. Phase 2 is y−x−1+zy=0, and phase 5 is x−y−1+zx=0. Each line has M points (1+z is odd). Each diagonal requires opposite parities and the two diagonals are disjoint: combining them would give z(x+y)=2 mod M, impossible for M≥4 and z=0 or M/2 (when M=4 and d≥2, z=0). The vertical-horizontal intersections contribute four, vertical-diagonal four and horizontal-diagonal four. There are no triple intersections because the vertical-horizontal ones are even-even. Thus the exact union is 6M−12, and the metric makes every higher-level lift of each point still admissible in the same phase(s).

Checked the exact union and double-phase counts on 39 finite boards up through 1024×1024. This is a fixed-invariant residue theorem. It does not say those zeros occur at integer dyadic Vieta values or at Fermat prime divisors.

Fresh archive links: [cyclic K14 six-phase reconstruction](https://github.com/eliottcassidy2000/math/blob/545872587f2704da486c6d506f23bec6f5618545/01-canon/theorems/THM-2514-cyclic-k14-factor-chart-and-six-phase-ordinary-degree-reconstruction.md) emphasizes keeping phase names; [six-direction affine cubic spans](https://github.com/eliottcassidy2000/math/blob/545872587f2704da486c6d506f23bec6f5618545/05-knowledge/results/affine_six_direction_cubic_span_geometry_20261210.md) distinguishes incidence geometry from raw direction count; [Gilbreath noncollinear wheel-pair census](https://github.com/eliottcassidy2000/math/blob/545872587f2704da486c6d506f23bec6f5618545/research/euclid_gilbreath_noncollinear_wheel_pair_count_sharp.md) keeps double intersections instead of treating chart occupancy as disjoint.
