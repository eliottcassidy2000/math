# One more edge column is exactly linear, and the fourth is linear too

Let a single spike be placed at distance j from the nearer boundary, with background range R. Continue the [first-three-column analysis](https://github.com/eliottcassidy2000/math/blob/a1a2783957b4c12d21a04400209ae8c6a8de9429/research/gilbreath-single-spike-edge-address-linear-two-columns.md).

* For j≤3, **H≥dR** suffices through depth d for arbitrary real backgrounds. This is sharp as a bound uniform over those columns, by the same boundary witness.
* For j≤4, **H≥(d+10)R** suffices for arbitrary real backgrounds.
* For j≤4 and binary backgrounds, **H≥(d+1)R** suffices at every depth. The +1 cannot be dropped from this uniform statement, by the previously reported depth-12 witness. This does not assert optimality at every individual depth.

All three are full-cone affine chart bounds, not bounds on the unperturbed prime row.

## 1. Columns one to three at a four-step return

Normalize R=1, let h_t∈[0,1] be the unmarked right neighbor, and let r_(t+1)=r_t−h_t be the endpoint live intercept, as in the earlier proof. At t=0 mod 4, columns 1,2,3 have flat values (f,g,w). Define
`z=|g−f|, f₂=|h_t−f|, w₁=|w−g|, w₂=|w₁−z|`.
The direct symbolic fold gives the next flat triple
`(|h_(t+2)−f₂|, |h_t+h_(t+1)−f−z|, |f₂−w₂|)`
and the live value in column 3 at time t+3 has intercept `r_t−K`, where `K=f+z+w₂`. The slopes in column 3 are 0001.

The invariant is the full box `0≤f≤1, 0≤g≤2, 0≤w≤1`. The new inequality is the shared-middle cancellation
`w₂=||w−g|−|f−g||≤|w−f|≤1`.
Together with f+z≤2 it preserves the box and gives K≤3, so the live debt ≤t+3. This proves the sharp claim through the fourth edge column (indices 0–3).

## 2. Column four at an eight-step return

At t=0 mod 8 let x be the flat value in column 4. In the first half-block let `S=w+w₁+w₂≤3` and `T=S−K=w+|w−g|−f−|f−g|`, so |T|≤2 by Lipschitzness in w or f. Let S',T' be the same quantities in the second half-block. Let A and B be the first and second four-step sums of h, each in [0,4]. Write (J(x)=|||x-w|-w₁|-w₂|) for the three flat folds. Then
`x_new=|A−K−T'−J(x)|`.
This follows by entering the live run at time t+4 with intercept r_t−K−J(x), subtracting the three second-half flats, then comparing the two live intercepts at the return. Also (J(x)=x-S) for (x≥S), and (J(x)≤\max(x,2)) always.

Let δ_t=t−Σ_(q<t) h_q. If x<S, then J(x)≤3, hence x_new≤8. If x≥S, the return is `|D−x|` for D=A+T−T'≤8. When x≤D this is ≤8; otherwise,
`x_new−δ_(t+8)=x−δ_t + B−8+T'−T ≤x−δ_t`.
Consequently x−δ_t≤8 at every strobe, from the initial bound x≤1. Inside the live run at times t+q, 4≤q≤7, the debt minus the time index is at most `−δ_t+K+J(x)+S'−q≤10`. The nonnegative endpoint background only improves the bound. This proves linear growth over real backgrounds without binary rounding.

## 3. Binary case: a finite invariant for all depths

When b is binary, the ordinary neighbor trace h is binary as well. The fold can be replayed on four relative intercepts e_j, with the full live intercept r_t+e_j. On equal slopes the update is an absolute difference. On unequal slopes subtract the flat relative intercept from the live one and add h_t. This gives the 12 integer lower states (f,g,w) in the invariant box at time zero modulo 8. Each block reads eight arbitrary bits h; upper bounds for this relaxed input are valid for actual backgrounds.

The [certificate](https://github.com/eliottcassidy2000/math/blob/8b69c8aac03586510fd164a1c9a6ff90c74d6971/research/gilbreath-single-spike-third-fourth-edge-linear-budget.js) retains, for each lower state and each x=0,…,7, a lower bound on δ, and for x≥8 an upper bound on x−δ. For the large stratum the entire return is affine x↦x−D, because x≥S and x≥D, and the internal live debts are affine of coefficient one in x. Thus the replay at x=100 reads exact constants for **all** x≥8, not a cutoff on amplitudes. On exits to x<8 it checks the finitely many x≥8 that can cross the cut, restoring δ≥max(0,x−upper). At every reachable block it checks the full internal live run. Four sweeps close the invariant and the largest possible debt minus its time index is at most one. The replay also checks the explicit depth-12 witness 0000010000011 with j=4 and terminal intercept −13. Any partial final block embeds in a complete block by extending the trace, so no last-block exception is needed.

For every fixed j≥4, the earlier column-wise recurrence now starts from bounded relative errors through column 3. It consequently gives O_j(R d^max(1,j−3)), improving the general power from j to j−3, though still not a uniform moving-middle result.
