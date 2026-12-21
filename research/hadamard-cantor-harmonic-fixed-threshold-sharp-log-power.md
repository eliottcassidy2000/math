# The first Cantor harmonic has an exact logarithmic threshold law

For the middle-thirds Cantor law ν, let H(W,δ)=#{1≤t≤W : |ν̂(t)|≥δ}. Write F(x)=∏_{j≥1}cos(πx/3^j), C=F(1), R=F(2/3)/F(1/3), and A_r=C^r R^(r mod 2) for r≥1. If δ>A_1 there are no such offsets. Otherwise, if r is the unique integer with A_(r+1)<δ≤A_r, then
```
H(W,δ) = Θ_δ((log W)^r).
```
The equality at each threshold is included. This addresses the single harmonic underlying the [polylog tail](./hardy-erdos367-cantor-near-resonant-polylog-tail.md) and uses the same C and R as the [pressure expansion](./shannon-erdos367-cantor-high-moment-two-excursion-asymptotic.md). It is not the sharp threshold for the whole residual, which combines harmonics.

## Balanced expansion: the exact product and parity condition

Apply balanced ternary to the **even** integer u=2t. Starting x=0, read its digits d∈{−1,0,1} from least significant upwards and update x→(x+d)/3. Continue by zeros; all states are centered in [−1/2,1/2], and taking absolute cosine values absorbs the integer carries in the Fourier product. Since F(x+d)=cos(π(x+d)/3)F((x+d)/3), including the infinite zero tail gives
```
|ν̂(t)|=|F(u)|=∏_{nonzero digits} F(x+d)/F(x).
```
F is positive decreasing on [0,3/2) and even there. Every such factor is at most one. The very first costs exactly C. A second digit's incoming state satisfies |x|≤1/3, so its factor is at most F(2/3)/F(1/3)=R, attained by an adjacent opposite digit. The total number of nonzero digits is even since 3≡1 mod 2. Thus the maximum at positive t is C R=|F(2)|.

## Upper bound by counting separated clusters

A nonzero digit has raw cosine factor at most √3/2 since |x+d|≥1/2. At fixed threshold δ this bounds the total number of nonzero digits by a constant depending only on δ. Choose a fixed gap G and group successive nonzero digits into clusters, starting a new cluster after at least G intervening zero digits. At each cluster start the absolute state is ≤3^−G/2. Its first normalized factor is therefore at most C+o_G(1). In every cluster with at least two nonzero digits the second factor is at most R+o_G(1): the first sends the state to absolute value at most 1/3+o_G(1), subsequent zero steps contract, and F(1−|x|)/F(|x|) bounds the second factor. All remaining factors are ≤1.

If the number s of clusters is odd, the parity condition forces at least one cluster with an even (and positive) number of nonzero digits. Thus the product is at most (C+o_G(1))^s (R+o_G(1))^(s mod 2). Since C<R<1, the sequence A_s strictly decreases. The bounded total digit count lets us choose one fixed G so no s≥r+1 can occur when δ>A_(r+1). Each cluster has bounded size and bounded internal gaps; only its location has O(log W) choices. Hence O((log W)^r).

## Lower bound, including at the threshold

For r even take r separated singleton clusters. For r odd take first a two-digit cluster of adjacent opposite signs (normalized cost CR exactly), followed by r−1 separated singleton clusters. Choose the sign of each successive singleton opposite to the sign of its incoming state. Its factor is F(1−|x|)/F(|x|)≥C; this direction of inequality is what admits δ=A_r without a limiting argument. Reflect all digits if necessary to make u positive. The resulting u is even. Allow the cluster locations to vary in a fixed-gap range of Θ(log W) digit levels with largest level ≤floor(log₃ W)−2, guaranteeing t≤W. Uniqueness of balanced expansion gives Ω((log W)^r) values.

For example, the first three transition thresholds are CR≈0.37145, C²≈0.21741, and C³R≈0.08076. Near the resonant grid 3^J the actual first harmonic differs from this fixed-offset Fourier coefficient by a tail factor; a threshold for the full supremum norm additionally needs control of the other harmonics.