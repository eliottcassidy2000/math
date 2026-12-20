# Exact area law for the width-normalized rare square pulse

The [log-width pulse theorem](https://github.com/eliottcassidy2000/math/blob/d6791b0b0da0832edd055701737325237a87d4d3/research/shannon-erdos935-maximal-square-log-time-path-law.md) gives the joint entry and exit of a rare repeated prime. It also gives an exact law for its *cumulative normalized budget*, which weighs early windows more heavily.

Let k(t)=floor(K exp(t)), take the same fixed L>0 and K→∞ with K≤X^(1/4), and define

    A_X = ∫₀ᴸ [K/(2 log K)] B(n,k(t))/k(t) dt.

For 0<x<1−exp(−L), put b=−log(x+exp(−L)). Then

    (log K) Pr(A_X>x) → 1+b−x exp(b).

Above 1−exp(−L) the scaled tail tends to zero. Conditional on ever seeing a positive mark, divide the displayed limit by 1+L. The conditional limiting law has an atom of size exp(−L)/(1+L) at its right endpoint, and no other atoms. This is a weak limit: the strict tail at the endpoint itself is not asserted, since the finite pulse height need not equal one.

## Calculation with both marked times retained

On a single limiting pulse with entry τ and independent Exp(1) lifetime D, the integral equals

    exp(−τ) [1−exp(−min(D,L−τ))].

The factor K/k(t) converges uniformly to exp(−t). The weighted integral is continuous at the limiting paths under J1: along a convergent sequence the functions are uniformly bounded and converge at continuity times of the limiting pulse. This justifies transporting the conditional law to the integral; only bounded tests or probabilities at continuity thresholds are needed, not uniform integrability on rare multiple-hit blocks.

For x in the stated interval, the integral exceeds x exactly when τ<b and D>−log(1−x exp(τ)). Its conditional probability given τ is therefore 1−x exp(τ) in that entry range. The unnormalized entry measure has a unit atom at zero and Lebesgue density one on (0,L). Integrating gives

    1−x + ∫₀ᵇ (1−x exp(τ)) dτ = 1+b−x exp(b).

The endpoint is attained only by an initial pulse that stays present through the entire window; that event has conditional probability exp(−L)/(1+L). In contrast, for the *unweighted* integral of B/(2 log K) the corresponding unnormalized tail is (1+L−x)exp(−x) for 0<x<L. Thus keeping or discarding the width normalization gives two different laws on exactly the same marked path. Neither law controls exceptional starts pointwise or resolves Erdős #935.
