# Replace the gate period by its linear recurrence length

The [periodic-gate cooling bound](https://github.com/eliottcassidy2000/math/blob/da2aa944592d85cbcd38c7407b3dd51b6779b530/research/gilbreath-periodic-binary-gates-uniform-cooling-criterion.md) charges proportional to the spatial period. The zero-run method actually charges the gate's **linear complexity**. A period-1,023 gate can therefore force a maximum drop every ten double steps, with no assumption on the number of peaks.

Let g be the binary gate, T its spatial shift, and A its monic minimum annihilating polynomial over F₂. Assume A has nonzero constant term, as it does for every periodic word. Write

     A(X)=(X+1)^ν R(X),      R(1)≠0,     r=deg R.

If r=0 the gate is eventually zero. If r>0, from time ν onward every nonzero gate row has the same minimum polynomial R and cannot contain r consecutive zeros. Consequently any bounded odd lane of height at most M≥2 cools within **ν+r(M−1)** double steps. If the original odd heights all have the same parity, a bound is max(ν,1)+r⌊M/2⌋; the first double step makes all its heights even, and future losses occur in units of at least two. These are uniform model bounds, not unconditional prime results.

## Why degree replaces period

The time map on the gate is T+1. For any polynomial P, P(T)(T+1)^ν g=0 iff A divides P(X)(X+1)^ν, iff R divides P. Since R is coprime to X+1, the same holds after any additional steps. On the recurrent gate space the recurrence has nonzero constant term and leading coefficient one, so a block of r zeros propagates both ways and would make the entire periodic word zero. A nonzero row therefore has no such block. The [maximum survival lemma](https://github.com/eliottcassidy2000/math/blob/1dcc86b7eb4cff65e54df4bccc97499805e151b3/research/gilbreath-binary-lane-maximum-survival-zero-run.md) makes each r-step block decrease a surviving maximum at least two in height by at least one. The odd-lane maximum cannot increase through the transient.

## Sharp first drop for primitive trace words

Take an element α of order 2^r−1 in F_(2^r), r≥2, and put g_j=Tr(β α^j), β nonzero. The map from β to the window of r successive outputs is invertible: 1,α,…,α^(r−1) is a field basis and trace pairing is nondegenerate. Thus a spatial shift realizes the window 0,…,0,1 with exactly r−1 initial zeros. The degree-r minimal polynomial is unchanged under time evolution, which simply multiplies β by 1+α. The spatial period is exactly 2^r−1 by trace nondegeneracy. A suitably aligned isolated left-edge peak stays at its full height for the first r−1 double steps, by the exact zero-run rule, and loses height at step r. Thus r is the sharp uniform first-drop block length in this family. The case r=10 separates the 1,023-site address period from the ten-bit linear state.

The distinction is between the number of visible sites and the degree of the relation carrying their state. This is a model for a certification strategy on a verified binary lane, not evidence that the prime-2 wall contains that gate.
