# Two live primes: an exact cycle law and a variance-sharp random tail

In the [large-prime conditional model](https://github.com/eliottcassidy2000/abstract-structures/blob/1c89af8a41cfb4d2a6c45a831541ad2961537cd6/research/twin-rough-prime-conditional-root-concentration.md), fix odd q, one residue r modulo q, an octave X<n<=2X, and Y>sqrt(2X+2). Freeze signs at primes <=Y and at the divisors of q. Here retain only the starts in that residue for which **both** n and n+2 have an unfrozen prime factor, and allow any fixed real row weights w_n. Assume q>=X/Y, and write K=(2X+2)/Y. For a nonempty bank K>=1. If
```
K^4 ((1+2/X)^4 - 1) < 1,
```
the conditional weighted sum obeys the independent-sign Gaussian bound with its exact variance V=sum w_n²:
```
E exp(t S | frozen) <= exp(t² V/2).
```
In particular any fixed Y=X^beta with beta>3/4 meets the numerical condition for large X. The resulting tail is <=2 exp(-s²/(2V)) for V>0. This is a result only on the two-live sector of the random model.

## Arithmetic girth

Make one directed edge p->p' for a row n=ap, n+2=bp'. The live primes are unique at each endpoint by Y>sqrt(2X+2). Every live prime occurs at most once in each position: the two conditions on that position and the original root give one congruence class modulo 2pq, with spacing >X. Hence the dependency graph is a disjoint union of directed paths and directed cycles (possibly antiparallel pairs before imposing the girth bound). On a cycle of length l the primes telescope, so
```
B/A = product_edges (n+2)/n,  where A=product a, B=product b.
```
Here B>A are integers and A<=K^l. Therefore 1/K^l <= (1+2/X)^l-1. The displayed hypothesis excludes all l<=4, since both K^l and (1+2/X)^l-1 increase in l for K>=1. This bound is independent of the frozen signs. It separates allowed whole-bank four-cycle trades from what two sufficiently large unfrozen primes can carry in one root.

## Exact exponential moment

Each edge reads an endpoint sign product times a deterministic frozen sign. On a path the sign vector is independent and uniform. On a cycle its law is uniform on the sign vectors with product equal to the product of the frozen edge signs. Components are independent. Hence the exact cycle exponential moment is
```
product_i cosh(t w_i) * [1 + sigma product_i tanh(t w_i)]
```
where sigma is the frozen product for that cycle. Distinct edge products are orthogonal because the graph has no repeated unordered edges after the girth bound, so V really is the conditional variance.

For the Gaussian comparison put z_i=|tanh(t w_i)|. For 0<=z<1 write
```
D(z) = (atanh z)^2/2 + log(1-z²)/2
     >= z^4/12 + (4/45) z^6 + (71/840) z^8.
```
The inequality follows by differentiating: D'(z)=(atanh(z)-z)/(1-z²) has nonnegative Taylor coefficients. For l>=6, the first two terms already show D(z)>=z^l/l, since 1/12+4/45>1/6. For l=5 it suffices that 1/12-z/5+(4/45)z²+(71/840)z⁴>=0 on [0,1]. Lower-bound z² and z⁴ by their tangents at 5/8; the resulting affine function is positive at both endpoints by rational arithmetic. Thus for all l>=5,
```
log(1+sigma product tanh(t w_i))
   <= product z_i <= (sum z_i^l)/l <= sum D(z_i).
```
The middle inequality is arithmetic-geometric mean. Absorb this deficit into the product of coshes; this proves the variance-sharp bound component by component. There is no room to decrease V in such an all-t bound, by expanding at t=0. Degree-two alone would not suffice: a positive parity constraint on a four-cycle adds a positive fourth-order term to the logarithmic moment, defeating the independent Gaussian proxy at small t.

Rows with only one live prime can create extra signed constraints if included, and rows with none can carry a deterministic bias. Neither is claimed controlled here; nor does the calculation give cancellation for the actual Liouville function.
