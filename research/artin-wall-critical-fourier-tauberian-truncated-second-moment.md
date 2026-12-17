# Critical Artin Fourier converse: second moment, not strip counts

For the [critical square-summable profile](https://github.com/eliottcassidy2000/math/blob/feb0f274bcc494a4c88ea240eb26dad8b3974364/research/artin-wall-fourier-endpoint-counting-laws.md), the converse recovers a different observable than the [logarithmic Fourier converse](https://github.com/eliottcassidy2000/absolute-shtuka/blob/29afc5c0a124dd8c27ef48fd72e031b2fc4da378/research/artin-wall-log-fourier-tauberian-converse.md). Put D(t)=sum_i K(tb_i) and v=4/45, and suppose sum b_i²<∞. For every γ>0 and A>0,
```
D(t) ~ A t²/(log t)^γ
  if and only if
sum_(b_i≤u) b_i² ~ (A/v)/(log(1/u))^γ.
```
The unweighted count need not have the corresponding critical asymptotic at all: it can have fixed-amplitude oscillations.

## Proof of the equivalence

Put T=log t, s_i=−log b_i, and μ=Σ b_i² δ_(s_i). Let H(T)=μ([T,∞)). Then
```
W(T)=exp(−2T)D(exp T)=integral g(T−s) dμ(s),
g(z)=exp(−2z)K(exp z).
```
The difference k(z)=g(z)−v·1_(z≤0) is absolutely integrable with exponential decay at both ends, by the small-argument Taylor series and large-argument Fresnel estimate. All endpoints cited below can use either convention at a single jump; time integrals ignore such endpoints.

If H(T)~B T^−γ, the contribution of k to W(T) is o(T^−γ). For any fixed 0<ε<1/2, outside |T−s|≤εT it is exponentially small times μ(R). Inside, it is bounded by sup|k| times H((1−ε)T)−H((1+ε)T+1), which is O(ε T^−γ)+o(T^−γ). Let ε decrease to zero.

Conversely suppose W(T)~A T^−γ. The kernel g is nonnegative and is at least v/2 at sufficiently negative argument, so evaluating W at T minus a fixed constant gives H(T)=O(T^−γ). Now integrate the error W−vH over either [T,(1+ε)T] or [(1−ε)T,T]. For s<T/2 its absolute integral is exponentially small for fixed ε<1/4; for s≥T/2 it is at most ||k||_1 H(T/2)=O(T^−γ). Consequently the averaged error is O_ε(T^−γ−1). Monotonicity of H sandwiches H(T) between the two averages of H, which in turn match the averages of W/v up to this lower-order error. Take T to infinity, then ε to zero. This proves the converse without a Mellin nonvanishing assumption.

## Why counts do not follow

For β=γ+1>1 and a fixed sufficiently small η>0, prescribe the counting function in log coordinates for all sufficiently large T to be the integer step function
```
N(exp(−T)) = floor(C exp(2T) T^−β (1+η sin T)).
```
The underlying differentiable function increases eventually, so this is realized by positive point weights at its jump thresholds (choosing the finite initial entries at the first threshold). Partial summation gives a truncated second moment asymptotic to (2C/(β−1))T^(1−β): the sine contribution to the integral is O(T^−β) by integration by parts, as is the counting boundary term. Integer rounding contributes exponentially little. Thus this profile and the nonoscillating count have the same leading critical Fourier law, but their normalized raw counts behave differently. This is a genuine inverse limit of the exact scalar Fourier residual, not a finite-sample or arithmetic-grid inference.
