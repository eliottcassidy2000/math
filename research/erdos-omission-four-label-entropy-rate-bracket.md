# The four-label carry's exact dimension and entropy bracket

[Euler's three-bit bound](https://github.com/eliottcassidy2000/math/blob/505a78a7b7685e4270cb2c01266eeec67f00b6f6/research/euler-omission-four-label-strict-entropy-dimension.md) does not require any finite-memory assumption. In fact no finite output memory works. Instead, condition on the *one buried seam state at the far end* of the prefix. This gives both an upper and a lower sequence converging to the exact Hausdorff dimension.

## Two-sided entropy squeeze

Use row/column order (1,0),(1,1),(2,0),(2,1),(3,0),(3,1) for the [six-state matrices M_b](https://github.com/eliottcassidy2000/math/blob/3940cbcd6e90b31c8f4b84aa1caeb7b468cfef19/research/erdos-omission-four-label-binary-carry-gluing.md). Let w=(3,1,2,2,1,3)/4 and a=(1,1,4,4,1,1)/6. Then X_i=(S_i,C_i) is a stationary six-state chain, with emitted-bit transitions
```
Q_b[x,y] = (M_b[x,y]/8) w_y/w_x,
law(X_0=x) = a_x w_x.
```
This follows by conditioning the raw Markov tail on C_i=c: once the next state and its carry are named, the constraint on the old carry has used no additional future information. The telescoping factors recover the original cylinder probabilities.

In bits, let U_h=H(B_h | B_1,…,B_(h−1)) and L_h=H(B_h | X_0,B_1,…,B_(h−1)). If D is the entropy rate, then
```
L_h ≤ D ≤ U_h,    U_h−L_h = I(X_0;B_h | B_1,…,B_(h−1)).
```
For the lower bound use a two-sided stationary realization: given X_0 the distant past cannot affect the future emissions. The upper bound follows from dropping the distant past. The lower bounds increase, since at each longer prefix one can also reveal X_1, after which the first transition is irrelevant and the remaining computation is the old lower bound by stationarity. The upper bounds decrease. By the information chain rule the total gap summed over all h is at most H(X_0) ≤ log₂6. In particular the two sequences squeeze the same limit, and the gap at depth h is at most log₂6/h.

Numerical evaluation of the exact finite sums gives:
```
 h       lower L_h         upper U_h
 4       .8897987258       .9084785053
 8       .9022449608       .9058400845
12       .9048187908       .9054139972
16       .9052549578       .9053488807
18       .9053046834       .9053417094
```
Replay: for each word b of length h or h−1 compute j_x(b)=a_x e_x^T M_(b1)…M_(bn) w / 8^n. Apply −Σ p log₂p to the word totals Σ_x j_x(b) for the upper block entropy, and to the joint masses j_x(b) for the lower block entropy (subtracting at successive n cancels H(X_0)). The displayed evaluations are rounded; the finite expressions provide the bounds without rounding.

Shannon–McMillan–Breiman applies to the stationary ergodic bit factor. Hence typical dyadic cylinder mass is 2^(−h(D+o(1))). This gives Hausdorff dimension D for the probability law (infimum of dimensions of full-measure sets), with the same lower bound for every positive-measure set. For the lower bound, restrict to a positive-mass typical subset where all sufficiently fine dyadic cylinder masses are ≤2^(−h(D−ε)). An ordinary interval at that scale meets at most two such dyadic cells, giving the mass-distribution bound. The reverse cover uses at most 2^(h(D+ε)) typical cells at level h. Conditioning on S_0=1 or subdividing by the integer carry preserves the lower bound by domination by a constant times the stationary fractional law; the stationary upper cover also serves each conditional law. Thus D is the exact dimension of the original deficit law, not just an upper bound on it.

## Every finite output order fails

For h≥2 the stationary probability of an all-zero prefix is
```
P(0^h) = [6·4^h + 416·6^(h−2)] / (24·8^h).
```
Indeed the first persistent orbit in M_0 is the (1,0) loop of weight 4, giving weighted contribution 6·4^h after including entry from (2,0). The other persistent orbit is the (2,1) loop of weight 6, with total first-step entry 32 in the unnormalized vector (1,1,4,4,1,1). It can exit only at the last step to (3,0); final weights 2 and 1 give the second term. Consequently P(0^(h+1))/P(0^h) increases strictly to 3/4, since it is a weighted average of 1/2 and 3/4 and the weight of 3/4 strictly increases. A finite-order stationary Markov chain would make that ratio constant beyond its order. So the finite hidden register is exact, but no finite window of observed bits is exact.

Archive transfers: the [atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/main/cards/kaczynski-observation-gluing-atlas.md) separates overlap coherence from optimization; the seam gives computable entropy without pretending that the omitted past is irrelevant. [Euler's dyadic spectrum](https://github.com/eliottcassidy2000/math/blob/25b39253ac9c4ac928363802e7615cb96046ad3d/research/euler-omission-near-worst-dyadic-dimension-spectrum.md) has independent switches and needs no hidden conditioning. The [historical K4/Lucas receipt](https://github.com/eliottcassidy2000/math/blob/9a92a3ae3e8550a54968a29caec138ffae43e6e6/research/gilbreath-historical-sign-flip-lucas-receipt.md) instead carries a named auxiliary bit across a projection; it supplies the analogy for conditioning on a marked seam, not a prime implication.

Scope: the reference omission-host model, not either unrestricted Erdős problem.
