# Repeated rectangle transport has a Diophantine rate and a rational-clock crossover

[Euler's folding law](https://github.com/eliottcassidy2000/abstract-structures/commit/f535f82a2b556cbb7ffb26c7f51aa1561156ba82) gives the limiting transport K_t of a near-optimal planar registration: on the Neumann cosine basis its eigenvalues are λ_j=cos(πjt). It also gives strong L² mixing at irrational t and exact rational clock modes. The rates and the behavior near rational tilts are explicit.

These statements concern composition of the **limiting** kernels, not compositions of arbitrary finite registrations whose joint weak limit is the same.

## Exact Sobolev mixing exponent

Let s>0 and give the mean-zero cosine Sobolev norm by Σ_(j≥1)(1+j²)^s |f̂_j|². For irrational t write
```
ω(t) = limsup_(j→∞) log(1/||jt||)/log j,
```
where ||·|| is distance to the nearest integer. Then
```
liminf_(N→∞) −log ||K_t^N||_(H^s_0→L²_0) / log N
 = s/(2ω(t)),
```
with value zero when ω(t)=∞. For badly approximable t, the norm is Θ_(t,s)(N^(−s/2)) for all large N. For every irrational t the L²_0→L²_0 norm is exactly 1 at every finite depth, so strong mixing does not imply uniform mixing without regularity.

Indeed the diagonal norm is exactly sup_(j≥1) (1+j²)^(−s/2)|cos(πjt)|^N. For 0≤x≤1/2 one has cos(πx)≤exp(−c x²), and for sufficiently small x also cos(πx)≥exp(−C x²) for positive absolute constants. Any lower bound ||jt||≥c_t j^(−τ) yields upper norm O(N^(−s/(2τ))) by optimizing j^(−s)exp(−c'N/j^(2τ)). If ω(t) is finite this applies to every τ>ω(t), giving the lower bound on the logarithmic decay exponent. Conversely, whenever ||jt||≤j^(−τ) for arbitrarily large j, take N=floor(j^(2τ)). That individual mode has magnitude bounded below by a positive absolute constant, giving the opposite logarithmic inequality for each τ<ω(t). The same argument gives exponent zero for Liouville t. For a badly approximable t, the uniform upper bound uses τ=1; Dirichlet's pigeonhole argument at denominator cap floor(sqrt(N)) gives a j≤sqrt(N) with ||jt||=O(N^(−1/2)), enough for the matching norm lower bound. The L² norm assertion uses irrational multiples arbitrarily close to integers.

## Heat crossover at a rational clock

Fix rational t₀=a/b in lowest terms and let t_N=t₀+δ_N be admissible in [0,1], with sqrt(N) δ_N→c. Then the even iterates K_(t_N)^(2N) converge strongly in L² to
```
Π_b · exp(c² Δ_Neu),
```
where Π_b retains exactly cosine modes j divisible by b, and Δ_Neu has eigenvalues −π²j². For b∤j the multiplier tends to zero exponentially along large N at fixed j, because |cos(πj t₀)|<1. For b|j one has cos(πj t_N)^(2N)=cos(πjδ_N)^(2N)→exp(−π²j²c²). All multipliers have modulus at most one, so termwise convergence gives strong convergence on all L². When c=0 the rational clock survives whole; c≠0 applies genuine heat smoothing just to that clock. Taking an even iterate removes the sign ambiguity that would otherwise produce a period-two factor.

The active comparison scale is therefore one over the square root of gluing depth, not one over depth. Near a fixed rational, exact and noisy-looking shapes can have close one-step couplings yet produce observably different residual clocks after large composition depth.
