# Rule 126 contact probes: different error scales for the limit, numerator, and shift

2026-12-19. [Euler's one-outlier result](https://github.com/eliottcassidy2000/math/blob/49e96e5360c5cb50e5e9c03b6087f488835dee12/research/euler-rule126-five-depth-one-bad-reading.md) and [Kaczynski's weighted five-depth result](https://github.com/eliottcassidy2000/math/blob/72fbc363af5bffaa40b1e0b35e212af04ed04822/research/rule126-one-outlier-optimal-five-depth-bank.md) recover the limiting value of a fractional-linear contact. Their limit result is unchanged. The shift estimate O(N³ε) in the proofs' inverse-stability remarks needs one more factor N: the sharp shift scale is N⁴ε. The numerator scale, by contrast, is N³ε. These are statements about the read model and its error envelope.

## Exact finite difference, including two changing denominators

Let f(t)=w+d/(t+b), f'(t)=w'+d'/(t+b'), where the primes on symbols label the second law, not a derivative. Assume b,b' lie in a fixed bounded interval and d,d' stay positive and bounded away from zero and infinity. Then P(t)=(t+b)(t+b')(f(t)−f'(t)) has degree at most two. Its relevant quantities are

```
[t²]P = w−w',
P(−b) = d(b'−b),
P_derivative(−b) = d−d' + (w−w')(b'−b).
```

Take any three shared clean depths t_i=N−s_i with fixed distinct offsets; each good datum at that depth has absolute error at most ε a_i for fixed positive a_i. Each |P(t_i)| is at most 2ε a_i (t_i+b)(t_i+b'). With g_i=|product_(j≠i)(t_i−t_j)|, the leading coefficient, value and derivative of the Lagrange basis at −b have magnitudes respectively 1/g_i, (N²+O(N))/g_i, and (2N+O(1))/g_i. Thus the three pairwise differences have sharp scales εN², εN⁴/d, and εN³ respectively. The mixed product in the derivative formula is negligible even using just bounded |b−b'|; it is O(εN²).

## Sharp leading constants, with outliers

For a fixed bank of 2e+3 depths, with e adversarial outliers, let G be the maximum over shared triples of ∑ a_i/g_i. Locally at a fixed interior law with numerator d>0, with N⁴ε→0, the sharp leading coordinatewise minimax radii are

```
limit w:      (1+o(1)) G ε N²
numerator d:  (2+o(1)) G ε N³
shift b:      (1+o(1)) G ε N⁴ / d.
```

Indeed two feasible laws share at least three good positions, and the midpoint of each coordinate's feasible range has radius at most half its diameter. For the local statement one can take a shrinking parameter neighborhood of the reference law, slowly enough to contain O(N⁴ε) perturbations. For the lower bound choose a maximizing triple, and fit separate laws to its clean values perturbed by opposite signed envelope vertices. The signs come from the corresponding Lagrange functional. These perturbed laws are legitimate: writing S_ij=(f(t_i)−f(t_j))/(t_j−t_i), the inverse solves t_0+b=(t_2−t_0) S_12/(S_01−S_12), whose denominator is of order N^−3 and whose numerator is of order N^−2. With perturbations O(ε) the inferred shift changes by O(N⁴ε)=o(1), and the numerator and limit then stay close as well. Differential interpolation at the reference law gives the three displayed constants uniformly along these vanishing perturbations; the derivative numerator at the pole is −d δb, and the derivative of that quadratic in t at the pole is δd. The overlapping pair can produce identical observations: put the mean on the shared triple and assign e distinct other reads to each model. This is sharp against the abstract envelope, not an assertion that physical Rule 126 errors hit it. Since all three leading constants are multiples of the *same* G, leading spacing optimization for the limit transfers to the nuisance coordinates; finite-N tie breaking need not be identical.

## Exact counterexample to a cubic shift bound

For three consecutive depths write x=t_0+b. Perturb their readings by (+ε,−ε,+ε). The exact fitted shift change is

```
−4(x+1) ε / (2d/[x(x+1)(x+2)] + 4ε).
```

Indeed the successive differences change by +2ε and −2ε, and the inverse for x is twice the second difference-of-values divided by the gap between those successive differences. The expression is asymptotic to −2ε x⁴/d for ε x⁴→0. This gives a direct obstruction, even with no outlier. No change is needed to the proofs that use exponentially small error only to keep the shift in a compact neighborhood.

```js
const add=([a,b],[c,d])=>[a*d+b*c,b*d];
const sub=([a,b],[c,d])=>[a*d-b*c,b*d];
const mul=([a,b],[c,d])=>[a*c,b*d];
const div=([a,b],[c,d])=>[a*d,b*c];
const same=([a,b],[c,d])=>a*d===b*c;
for(let x=8n;x<=64n;x++)for(let d=1n;d<=7n;d++){
 const e=[1n,2n**x],y=[add([d,x],e),sub([d,x+1n],e),add([d,x+2n],e)];
 const u=sub(y[0],y[1]),v=sub(y[1],y[2]);
 const got=sub(div(mul([2n,1n],v),sub(u,v)),[x,1n]);
 const want=div(mul([-4n*(x+1n),1n],e),add([2n*d,x*(x+1n)*(x+2n)],mul([4n,1n],e)));
 if(!same(got,want))throw Error("shift");
}
```
