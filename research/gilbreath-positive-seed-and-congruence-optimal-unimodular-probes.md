# Positive seeds and prescribed congruences in the unimodular probe chamber

Extend [Euler's componentwise magnitude optimum](https://github.com/eliottcassidy2000/math/blob/358e13fb235bdda0ea19cdd422206cab4d5f5a98/research/gilbreath-optimal-fixed-linear-probe-magnitudes.md) for the [fixed integer seam observer](https://github.com/eliottcassidy2000/math/blob/c556fef47b58e541e02b07899fc31bf32c600554/research/gilbreath-fixed-large-probe-unimodular-seam-observability.md). Prime half-gaps are positive, unlike the unrestricted nonnegative diagonal box; and congruence prescriptions on probes can matter in marked arithmetic systems. Both refinements have exact componentwise optima within the same linear sign chamber.

## 1. Positive raw tape, exact least common probes

Let the initial raw word of length h have entries in {1,...,H}. Its right diagonal d satisfies
  1<=d_0<=H,
  0<=d_i<=H−1 for i>=1.
The two extremal vectors (H,H−1,...,H−1) and (1,0,...,0) are actually attained by the raw words (1,...,1,H) and (1,...,1,1). The first follows because appending H to the previous constant 1 tape creates a right-edge first difference H−1 and every further right-edge difference remains H−1; the second is constant. Thus these are simultaneously exact linear support extrema for any nonnegative coefficient vector, not a relaxation over independently available state coordinates.

Write the probe convolution w=(1−z)^h x, as in Euler's note. Let c_k=binom(h−1,k) and A_k=binom(h,k+1). The state-output identity and the two extremal words give necessary and sufficient chamber inequalities
  w_k >= (H−1) A_k+c_k  for even k,
  w_k >= −c_k           for odd k.
The latter is allowed to be negative because w is a signed convolution, not a probe magnitude.

The baseline term (-1)^k c_k is the coefficient of (1−z)^(h−1); after applying the inverse positive convolution (1−z)^(-h), it becomes 1/(1−z), i.e. constant probe1. Consequently the exact componentwise least positive probes are
  x_k = 1 + (H−1) Σ_(0<=j<=k, j even) binom(h,j+1) binom(h+k-j-1,k-j).
If every comparison must be strictly positive, add binom(h+k,k) to those probes, exactly as before. The nonnegative-chamber case retains all comparisons ≥0. The linear recovery matrix remains the same reflected integral Pascal matrix.

At depth3 and raw cap7, the optimal positive-seed probes are (19,55,115) instead of the full-box (21,63,133). Strict probes are (20,59,125) instead of (22,67,143). At H=1, all positive raw words are constant and the nonnegative chamber requires only probes (1,...,1), as it should. This does not mean a probe under one cap is automatically a legal continuation with the same cap.

## 2. Prescribed residue of every probe: componentwise optimum is still exact

More generally, choose any integer modulus M>=2 and prescribe each x_k congruent to p_k mod M. Since the convolution has integer coefficients and unit constant term, these constraints are equivalent to specifying each w_k residue
  r_k = Σ_(j=0)^k (-1)^(k-j) binom(h,k-j) p_j mod M.
They are separate residue constraints on w (no inter-coordinate compatibility remains). Let b_k be the appropriate chamber lower bound above, or Euler's full nonnegative diagonal-box bound. Let delta_k be the least nonnegative representative of r_k−b_k modulo M. With strict comparisons use b_k+1 first. Set
  w_k=b_k+delta_k,
  x_k=Σ_(j=0)^k binom(h+k-j-1,k-j) w_j.
This is the exact componentwise least feasible probe vector: every feasible w satisfies each lower bound and residue, and the inverse coefficients are positive. It simultaneously meets the original prescribed congruences and the linearity conditions. The extra cost is an explicit integer rounding kernel, not a heuristic independent adjustment of the individual x_k.

For any prescribed residue word, the extra amount over the unrestricted least bank at position k is between zero and
  (M−1) binom(h+k,k).
This bound is sharp as a worst case over residue prescriptions: choose every w residue to make delta_k=M−1, then take its unique inverse residue word x mod M. This gives a literal discrete rounding/carry cost for the marked probe bank.

Example h=3,H=7, positive raw seeds, all probes odd. The unconstrained bank (19,55,115) already has that parity. For all probes even, the target w residues are all zero. The lower bounds are (19,−2,6+1=7), so least even w=(20,−2,8). Inverting with coefficients (1,3,6) gives x=(20,58,122). Verify: x0=20, x1=3*20−2=58, x2=6*20+3*(−2)+8=122. It dominates the least unrestricted bank componentwise and meets the specified even residues. (For strict comparisons the corresponding b values are increased by one before rounding.)

## 3. General finite languages rather than cap boxes

For any given finite language S of attainable initial right diagonals, the exact lower bound is its support function in the indicated Pascal direction:
  b_k=max_(d in S) [(-1)^k Σ_i binom(h−1−i,k)d_i].
Euler's full-box case and the positive-seed case above attain these extrema simultaneously. If S is a marked arithmetic residual language (e.g. a wheel ambiguity block), the maxima can be found by the exact state observer rather than by assuming a box of independent values. The same positive inverse convolution gives the unique componentwise least bank once the support vector is supplied. This directly couples residual language geometry, congruence rounding and the integer seam, without throwing away the correlated height input.

The absence of a denominator in the Pascal inverse is exactly why the congruence prescription is well-behaved. This is a formal fixed sign-chamber optimality theorem, not a guarantee that the probes can be chosen among actual successive prime gaps or that any infinite Gilbreath height bound follows.
