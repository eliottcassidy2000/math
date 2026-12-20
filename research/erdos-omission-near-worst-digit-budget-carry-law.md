# Near-worst digit budgets have an exact carry law and a fractal volume exponent

[Euler's missing-digit simplex](https://github.com/eliottcassidy2000/math/blob/ba8590bc90c3e6b5b44f33cd561acce04980ce54/research/euler-omission-all-worst-unit-digit-laws.md) classifies the exact worst label laws. Here the label vector is sampled uniformly on the ordinary probability simplex. The distribution of its deficit from the worst optimal digit cost has an exact small-deficit scaling, not just a Hausdorff dimension statement about the zero-deficit set.

Use p,k,d_* and N=N_(d_*) from that theorem, and let b=N/N_(d_*-1). A deficit smaller than 1/N enforces every maximum unresolved numerator through d_*: any missed integer numerator at those depths would cost at least 1/N. Away from a null set of cylinder faces, these vectors lie in the union of the charts
```
 w_i=(M_i+1-z_i)/N,   z_i>0,   sum_i z_i=1,
 0<=M_i<b,           sum_i M_i=N-(k-1).
```
There are C=[x^(N-(k-1))](1+x+...+x^(b-1))^k charts, each with uniform simplex mass N^(-(k-1)). This is only the initial saturated region: the z digits after the chart entry are not restricted.

## The deficit is read by a finite carry chain

Set S_j=Σ_i {p^j z_i}; then S_0=1 and S_j takes values 1,...,k-1 almost surely. Put Y=N times the expected-digit deficit. On an initial saturated chart,
```
 Y = sum_(j>=1) (S_j-1)/p^j.
```
This follows directly from the complement trick: each remainder of p^j N w_i is 1-{p^j z_i} away from the null boundary. The normalized numerator deficit at that level is therefore S_j-1.

If z is uniform on the section {0<z_i<1, Σz_i=s}, let V_s be its (k-1)-dimensional volume. The state process S is an exact Markov chain with transition probabilities
```
 P_(s,t) = p^(-(k-1)) [x^(p s-t)](1+x+...+x^(p-1))^k * V_t/V_s .
```
For the proof, a digit vector of sum ps-t changes z to p z minus those digits, with the whole t-section as its image. Its inverse branch is a similarity of ratio 1/p on that section. Uniform measure conditioned on the next state is therefore again uniform on the entire next section, not merely on a chosen digit box.

Let F(y)=P(Y<=y) starting at S_0=1. For 0<y<1/p the first state must be 1; otherwise its first digit already costs at least 1/p. The Markov property gives the exact recursion
```
F(y) = q F(p y),    q=binom(p+k-2,k-1)/p^(k-1).
```
Therefore for k>=3 the total simplex volume of label laws within epsilon of worst cost is exactly C N^(-(k-1)) F(N epsilon) for sufficiently small epsilon, with
```
 F(y) = Theta(y^((k-1)-log_p binom(p+k-2,k-1))).
```
The normalized coefficient is multiplicatively periodic on small scales. Its exponent is the codimension of Euler's worst-law set. For k=2 the chain has only state one and q=1: generically the deficit is zero within the initial saturated region.

## The dyadic ternary chart

At p=2,k=3 the two sections have equal volume by reflection. The transition matrix on states (1,2) is [[3/4,1/4],[1/4,3/4]], so Y is literally a binary digit expansion whose successive digits change with probability 1/4, starting with digit state zero. In particular E Y=1/3, since P(S_j=2)=(1-2^-j)/2. The law is singular by the strong law for its independent transition bits: almost every binary expansion under this law has switching frequency 1/4, compared with 1/2 for Lebesgue measure. Hence its small-y periodic coefficient is genuinely nonconstant (an exact pure power on a small interval would give positive absolutely continuous mass there). This is a near-extremal reference digit-budget distribution, not a finite-prime law.
