# All-order compression for the four-label carry

[Euler's order-three calculation](https://github.com/eliottcassidy2000/math/blob/b9f6c1f357236ce6fb6ecf7be6cff9a7c90853a6/research/euler-omission-four-label-order-three-dimension.md) starts with 216 states. At integer order q the computation actually needs at most binom(q+2,2) states, not 6^q. For order four this gives a 15-state matrix with a minimal scalar recurrence of order 12, and D₄ = 0.5531621686… (numerical evaluation of the exact root formula). The reductions at orders two and three are not the start of a universal 2q+1 upper bound.

## Track repetition before taking the tensor

In the [six-state carry](https://github.com/eliottcassidy2000/math/blob/3940cbcd6e90b31c8f4b84aa1caeb7b468cfef19/research/erdos-omission-four-label-binary-carry-gluing.md), a reported zero leaves only columns (0,3,4) (zero-based). A reported one leaves their reverses (5,2,1). Use the corresponding order in each case to store only three coordinates. Complementing the word reverses the hidden six coordinates and fixes the compressed description. Thus after the first bit all that matters is whether each new bit repeats or switches:
```
A = [4 0 0; 0 6 1; 0 0 0],    B = [0 4 4; 1 0 0; 0 4 0].
```
For the stationary law either first bit gives compressed initial row r=(8,32,8), and the terminal column is w=(3,2,1). A word of length h≥1 therefore has mass r C₁⋯C_(h−1) w/(24·8^h), where C_i is A or B. This exact identity keeps all marked word masses; it does not merely match the first moments.

Index the monomials by triples α with |α|=q, and let Φ_q(z)_α=z^α as a column. Let L_q(C) be the integer coefficient matrix defined by Φ_q(Cz)=L_q(C)Φ_q(z), and put T_q=L_q(A)+L_q(B). If v_α=binom(q;α)r^α, then the sum of the q-th powers of stationary word masses is exactly
```
2 v T_q^(h−1) Φ_q(w) / (24·8^h)^q.
```
Both endpoint vectors are strictly positive, so the exponential growth of the numerator is the spectral radius R_q=ρ(T_q), without a minimality calculation. For integer q≥2, D_q=log₂(8^q/R_q)/(q−1). Passing to the actual initial raw state or retaining the integer part leaves the exponent unchanged by the fixed-prefix split argument in [the collision calculation](https://github.com/eliottcassidy2000/math/blob/fa16304e23c3e6a2ba9d6796661bc5df892a7dc1/research/euler-omission-four-label-exact-collision-dimension.md).

## Order four: an exact replay certificate

The characteristic polynomial of T₄ is x³ times the following polynomial. Its largest positive root is about 1296.596163648:
```
x^12 − 3392 x^11 + 4250624 x^10 − 2449825792 x^9
 + 644649779200 x^8 − 60045167427584 x^7
 − 598695556939776 x^6 + 368347132723200 x^5
 + 943851155291635712 x^4 + 47596239885306953728 x^3
 + 1259348319201052852224 x^2 − 3925841838374389809152 x
 − 73602508854101110947840.
```
To replay, enumerate i=0,…,q then j=0,…,q−i with α=(i,j,q−i−j), and form each row by expanding ∏_t (Σ_u C_(t,u) z_u)^(α_t). The characteristic coefficients follow by N=I and then N←T₄ N, c_j=−tr(N)/j, N←N+c_j I for j=1,…,15. For s_n=v T₄^n Φ₄(w), the first five values are
```
84934656, 73014444032, 73649092558848,
79684838554075136, 90834776454256918528.
```
For the 12-state scalar claim on the tail, one further verifies v T₄³ times the displayed degree-12 polynomial of T₄ is the zero row by Cayley–Hamilton. The Hankel matrix (s_(3+i+j))_(0≤i,j<12) has nonzero determinant modulo 1,000,003 (the determinant is 562435), so the recurrence has minimal order 12 after any sufficiently late start. Here the degree-12 polynomial has nonzero constant, so the Hankel nondegeneracy propagates to later offsets by the recurrence. The corresponding dimension is one third of log₂(4096/R₄).

The atlas's [marked quotient principle](https://github.com/eliottcassidy2000/abstract-structures/blob/main/cards/kaczynski-observation-gluing-atlas.md) requires keeping the marking that survives projection. Here that marking is the current reported bit, and erasing it is valid only after rewriting the next update as repeat versus switch. The symmetric-power step then merges *exchangeable draws*, not hidden states. Unlike [independent three-label flips](https://github.com/eliottcassidy2000/math/blob/25b39253ac9c4ac928363802e7615cb96046ad3d/research/euler-omission-near-worst-dyadic-dimension-spectrum.md), the switch train in the four-label case retains the full three-coordinate state. The [two-envelope switch penalty](https://github.com/eliottcassidy2000/math/blob/5eb0a68670d84658aed1154f48a5971a1114f579/research/erdos-omission-four-label-sharp-holder-switch-penalty.md) contracts that same marked transition but targets extreme mass rather than a finite moment.

Scope: an exact law of the omission-host reference model, not a bound for the unrestricted Erdős problems.
