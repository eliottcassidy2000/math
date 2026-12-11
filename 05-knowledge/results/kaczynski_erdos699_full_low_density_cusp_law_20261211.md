# The low-density #699 cusp is explicit all the way to H² addresses

Write H=lambda/2, and let N_H be the primitive sign-class count for a Haar unimodular lattice in [-H,H]². For every 0<b<1,
```
lim_(H->infinity) H² P(N_H<=b H²) =
 F(b) = (2/zeta(2)) [1/b + (1-b) log(1-b)/b²].
```
Moreover, for any fixed b_0<1, uniformly over 2<=k<=b_0 H², for all sufficiently large H the exact point mass is
```
P(N_H=k) = H^-4 integral_(-1)^1 (1-|v|) F'((k-1+v)/H²) dv
         = H^-4 F'((k-1)/H²) + O_(b_0)(H^-8).
```
This extends the fixed-count and k<=H shear laws to a positive fraction of the square's area. At b down to zero, F tends to 1/zeta(2) and F'(0)=1/(3 zeta(2)), consistent with the lower scales. At b up to 1 the cumulative coefficient tends to 2/zeta(2), with a logarithmically divergent derivative. The statement is Haar geometry; any rational-address application takes the row limit first.

## Why every non-cusp contributes at least H² at leading order

In the shortest-vector row formula put S(x)=sum_{m<=x} phi(m)/m. The elementary inequality
```
S(k)>=(k+1)/2  for integral k>=1
```
follows by the union bound S(k)>=k(1-sum_p p^-2). The latter prime sum is below .456: add the primes at most 100 (sum <.45043) and bound the remaining odd reciprocal squares by 1/(2*99). This proves the assertion for k>=12; k=1,...,11 are immediate finite totient sums (the first two are equalities).

For t>=1, the leading row coefficient is W=(2/t) E S(X), where X is uniform on [a,b']=[t(1-kappa),t(1+kappa)]. This is because ell_kappa(s)=2 P(X>=ts). If a>=1, S(X)>=X/2 directly. If a<1, the loss against X/2 on [a,1] is at most integral_a^1 x/2 dx. But b'>=2-a, and on [1,2-a] the gain guaranteed by S(x)>= (floor(x)+1)/2 is exactly that same integral after reflecting x->2-x. Therefore E S(X)>=t/2 and W>=1. At kappa=0 use S(t)>=t/2 directly. The uniform row counting error is O(H log H), so for each b_0<1 all counts <=b_0 H² must have t<1 once H is large.

## The one-row density and exact shear convolution

When t<1 the only possible nonzero row is row 1. Below t_0=1/(1+kappa) it does not enter; above t_0 its length in lattice steps divided by H² is
```
L = ((1+kappa)t-1)/(kappa t²).
```
For 0<L<1 the inverse t is t_L=2/(1+kappa+sqrt((1+kappa)^2-4 L kappa)). Haar's marked short-vector density is (4/zeta(2)) H^-2 t dt d kappa on the folded sector, with uniform basis shear modulo 1. Consequently the scaled cumulative law for this continuous row length is (2/zeta(2)) integral_0^1 t_b² d kappa; it includes the atom at zero from below t_0.

Invert the relation kappa=(1-t)/(t(1-bt)). If t*=1/(1+sqrt(1-b)), integration by parts gives
```
integral_0^1 t_b² d kappa = t*²+2 integral_(t*)^1 (1-t)/(1-bt) dt
                          = 1/b+(1-b)log(1-b)/b².
```
The raw discrete count in row 1 under uniform shear equals m with probability (1-|H² L-m|)_+. For k>=2 put m=k-1 and integrate this triangular kernel against the continuous row-length law H^-2 dF(L); it does not see the atom at zero. This yields the exact convolution in the statement. A centered Taylor expansion gives the uniform error because F has bounded derivatives on every strict subinterval below 1, including its analytic extension at zero. The cumulative limit follows too, since the discrete count differs from 1+H² L by at most one there. A threshold b=0 is interpreted only after the large-H limit.

Archive prompts: totient-weighted Farey survival (5cd94ef8), the triangular continuation shear-delay law (e364bf39), and the periodic three-term edge law (bfd9383c). They suggested proving a parity-free bulk lower bound, then keeping the exact shear rather than replacing its discrete roundoff.
