# Single-spike addresses near the edge: an exact linear budget

Continue the [two-step flat budget](https://github.com/eliottcassidy2000/math/blob/6be4276decb0987b28596f139c570c05a473925f/research/gilbreath-moving-spike-two-step-flat-budget.md). Let the top interval have d+1 cells and background range R. Put one spike of size H in position j, indexed from the left. If min(j,d−j)≤2, the entire cone follows the affine Rule 90 chart for **H≥dR**. This is the exact worst-case threshold for the class, even for binary backgrounds. More generally a spike at bounded distance k from either edge has a polynomial upper bound O_k(R d^max(1,k)) rather than an exponential one.

## Keep the right endpoint's intercept as a common reference

Reflect if needed so the marked input is at position j=k. Work symbolically at large positive H and translate and scale so the background lies in [0,1]. Index the affected columns by r=j−i; r=0 is directly below the spike in the left-aligned array. Columns to its right never see the spike and stay in [0,1]. Extend the input arbitrarily within the cap to the right if needed to discuss all clocks; no new cells enter the original cone.

Let h_t be the ordinary height in the first column to the right at time t. The live intercept r_t in column 0 obeys r_(t+1)=r_t−h_t, so r_t≥−t. The slope in column k at time t is the parity of binomial(t,k). Therefore column 1 is flat at even t, live at odd t. Call its flat intercept f at an even time t. The next live intercept is r_t−f; the next flat intercept is |h_t−f|. Starting from f in [0,1], it stays there, and the live debt never exceeds its time index.

Column 2 follows the repeating slope word 0011. At time t≡0 mod 4, call its flat intercept g and column 1's f. In consecutive times t+1,t+2,t+3,t+4, its intercepts are

    z = |g−f|,
    r_t−f−z,
    r_t−f−z−f_(t+2),
    |h_t+h_(t+1)−f−z|.

Starting with 0≤g≤2, one has 0≤f+z=max(g,2f−g)≤2 and 0≤h_t+h_(t+1)≤2. Therefore the flat states stay in [0,2] and the two live debts never exceed their time indices. This proves H≥dR sufficient. At depth d−j the column-0 value is still present, even if the apex at time d is outside column 0. The class-wide bound dR is attained by j=0 with b=(0,1,0,…,0), which gives h_t=1 throughout and terminal intercept −d. For each fixed j≤2 the worst-case threshold is between (d−j)R and dR, so its linear coefficient is exactly R.

## An arbitrary fixed number of edge columns

Represent each formal cell in column k as sH+s r_t+e, with s its Rule 90 slope. Equal slopes cancel the reference before the absolute difference. Unequal slopes retain one copy of it; passing from r_t to r_(t+1) then adds h_t. Thus for the supremum E_k(t) of |e| in column k over backgrounds, E_0(t)=0, E_k(0)≤1, and

    E_k(t+1)≤E_k(t)+E_(k−1)(t)+1.

Absorb the inhomogeneous term by setting F_k=E_k+1, giving the convenient uniform bound E_k(t)+1≤2 sum_(i=0)^k binomial(t,i), with the same bound for F_0=1. In particular d+2 sum_(i=0)^k binomial(d,i) bounds every live debt in the width-k strip. This is a named-column bound, not a uniform polynomial for moving-middle spikes.

Indeed the endpoint coefficient is not globally sharp: at d=12, j=4, the binary background 0000010000011 has apex slope one and intercept −13. Both facts can be reproduced using the symbolic fold: for equal slopes use (0,|a−b|); for different slopes use (1, live intercept−flat intercept). The obstruction and the improvement both depend on retaining the four input states of the marked XOR, not merely the output. Neither gives a bound for unperturbed prime gaps.
