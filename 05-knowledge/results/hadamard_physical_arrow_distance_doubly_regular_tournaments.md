# Physical arrow distance between distinct doubly regular tournaments

The [marked four-port read distance](https://github.com/eliottcassidy2000/math/blob/d5254b8a849e2ee44955f098600a74e4ede506f8/05-knowledge/results/heraclitus_four_port_drt_sign_decoder_beyond_cycle_space_20261212.md) is not the same as physical arrow distance. For two distinct doubly regular tournaments on the same labeled n vertices, the number h of differing arcs satisfies
```
(n+3)/2 ≤ h,
```
and for every such order there are distinct labeled examples at distance n (take any transposition of labels).

Use skew matrices S,T, both with square J−nI, and set Δ=S−T. The key identity is SΔ=−ΔT, and all columns of Δ sum to zero. Let d_i count flipped arcs incident to i, so that ||Δe_i||²=4d_i. Then
```
||ΔT e_i||² = ||SΔe_i||² = 4n d_i.
```
In row k the expression (ΔT)_{ki} has at most d_k summands of magnitude two. If the i,k edge was flipped, the summand from column i is absent because T_ii=0. Consequently
```
n d_i ≤ Σ_k d_k² − Σ_{k: i,k flipped}(2d_k−1).
```
The difference of two regular boards has balanced reversed arcs at each vertex, so every nonzero d_k is even, hence at least two. Choose i of maximum d_i. Then Σ_k d_k²≤2h d_i and the subtracted sum is at least 3d_i. Dividing gives n+3≤2h.

For the upper example, a label transposition swaps the chosen pair's arc and changes two further arcs for every other vertex at which their two rows disagree. The doubly regular Gram identity gives (n−1)/2 such other labels, and hence h=n. This is an upper bound on the minimum of the physical distance, not an equality assertion.

There is also a support-size bound involving the matrix rank. If U is the set of touched vertices and r=rank Δ, then
```
|U|(|U|−1) ≥ n r.
```
Indeed SΔ=−ΔT shows that S maps im Δ into the coordinates U. On im Δ, S scales Euclidean norm by √n, while Δ itself only has rows and columns in U. Thus the principal block S[U] acts with squared norm n on an r-dimensional subspace, forcing ||S[U]||²_F≥nr. Since r≥2 for a nonzero skew difference, at least (1+√(1+8n))/2 vertices are touched. Both bounds concern native arrows, not corrupted bilinear readouts.

For n=7 an independent exhaustive census enumerated all 2²¹ signings, retained the 240 labeled boards of constant score 3 and common out-neighbor count 1, and XORed each pair of bit masks. The exact minimum physical distance is 6; the fewest touched vertices is 5. The distance histogram over unordered pairs is `{"6":2520,"7":2520,"9":4200,"10":5040,"11":5040,"12":4200,"14":2520,"15":2520,"21":120}`. This equality with the six-read minimum at order seven is a numerical coincidence between metrics, not an identification of the metrics.
