# Independent Gilbreath switches can share guards only at an exponential gap cost

2026-12-12. Extends [the local arithmetic switch classification](kaczynski_gilbreath_hidden_move_modular_classification_20261212.md) and [Euler's sharp span law for disjoint variable-shape switches](https://app.slack.com/archives/C0CR5PHT4LR/p1797062825647049). Here independence means a fixed collection of marked point slots each has two fixed distinct positions, and **every** combination gives ordered points with the same entire first difference row of the half-gaps. Joint admissibility means the union of all possible point positions is admissible under a common translation.

**Spacing.** Any two marked points have index separation at least three. At separation three they share a guard gap and must have the same midpoint half-gap a. At separation four they can share an endpoint without equating their midpoint half-gaps.

To see this, vary just one marker. Its incident gaps must swap (their sum and absolute difference are fixed), and both its adjacent guard gaps must equal their midpoint a. If another marker is at index distance one, varying it changes one of the two points whose midpoint is the fixed two-position mean of the first marker, contradiction. At index distance two it changes one of the necessary guard gaps without changing that midpoint. At distance three the common guard gap is required to equal both midpoint half-gaps, as claimed. These conclusions concern interior switches with both guards present. At most two endpoint exceptions can be removed in a finite word.

**Consequent span law.** Sharing sites in this independent single-point model does not beat the log² factor. From k marked points take every other one in index order: their guard intervals are disjoint because their centers are then at least six indices apart. These are still jointly admissible and still in the same total span. The disjoint-variable-shape lower bound therefore applies to at least floor(k/2) of them. Its matching upper bound already used disjoint switches. The lower bound also survives the same subexponentially small admissible fraction as the disjoint result: projection onto the selected bits retains at least the original fraction, because each selected assignment has at most 2^(k−floor(k/2)) lifts. For the shared-guard chain's exponential lower bound even one admissible assignment suffices, since its two fixed rails occur in every assignment. Thus the least span stays Θ(k log² k) for the full independent single-point model. A further gain requires a move with more than one moved point per bit, a weaker first-difference condition, or dependence among the moves.

## Exact exponential cost for one maximal-sharing chain

Let M_r be the least cap on normalized gaps for a jointly admissible chain of r first-row switches at consecutive index separations three, i.e. every adjacent pair shares its guard gap. Then

    log M_r = (3/2 + o(1)) r.

All guards have the same value a. After translation the fixed normalized points contain the two entire rails

    3a j and 3a j + a,      0<=j<=r.

For any prime p>=5 not dividing a, reduce by multiplying with (3a)^(-1) mod p. These become two cyclic intervals of length r+1 separated by the offset 3^(-1) mod p. The larger of the two circular gaps between their initial positions equals ceil(2p/3) for p=1 mod 3 and floor(2p/3) for p=2 mod 3, by the formulas for 3^(-1). Thus when p<=3(r+1)/2 the rails already fill F_p, a contradiction to admissibility. Every such p must divide a, giving log M_r>=log a>=(3/2+o(1))r by the prime number theorem. Notice that just one of the rails would give coefficient 1, not 3/2.

For the matching construction put y=floor(3(r+1)/2)+2, let Q be the odd primorial through y, and set a=r² Q (use r>=2). The chain has half-gaps

    a, a−d_0, a+d_0, a, a−d_1, a+d_1, a, ..., a−d_(r−1), a+d_(r−1), a,

with each independent pair optionally swapped and each 0<d_j<a. The fixed rails above and the movable pairs (3j+2)a±d_j are all its possible points. There are 4r+2 sites. Choose d_j=Q v_j for integers 1<=v_j<r², subject to the following restrictions.

For p<=y, all positions are multiples of Q in normalized coordinates (odd absolute translation accounts for p=2), so they omit a class. For each prime y<p<=4r+2, choose one class omitted by the fixed rails; such a class exists by the same larger-gap calculation (or automatically if p divides a). For one marker j, avoiding that class at both alternatives excludes at most two residue classes of v_j mod p. The forbidden proportion among 1<=v_j<r² is bounded by

    2 sum_(y<p<=4r+2) 1/p + 2π(4r+2)/(r²−1) = o(1),

by Chebyshev's prime-count upper bound (y is proportional to r). Thus one can choose every v_j independently with all conditions. Larger primes are automatic since their modulus exceeds the number of sites. Each gap is at most 2a, giving log M_r<=log(2r²Q)=(3/2+o(1))r. Every choice within this jointly admissible chain has identical first difference row because the shared a is exactly the midpoint guard for each swap.

This is an obstruction and a sharp construction at the level of admissible positions, not occurrence of a corresponding long block of genuine primes.
