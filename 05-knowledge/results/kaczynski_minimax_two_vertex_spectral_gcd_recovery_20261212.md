# Exact worst cores for random two-vertex spectral recovery

Extend [Euler's per-primary recovery law](https://github.com/eliottcassidy2000/math/blob/8f6734186962e095a2f8586185a2e7e062ba5a10/05-knowledge/results/euler_half_characteristic_two_vertex_random_gcd_primary_law_20261212.md). Over F_q of even characteristic, let m be the half-degree of the hidden core. Recover P with one joining-edge toggle as in the linked protocol, then use r independent random sibling pair charts and gcd with P. List all monic irreducibles over F_q by increasing degree; keep the longest initial segment whose total degree is at most m. If that segment has degrees d_1,...,d_J, the exact worst-case success probability over cores of half-degree m is
```
product_(i=1..J) (1−(q^(−d_i)+q^(−2d_i)−q^(−3d_i))^r).
```
It is attained by a core whose paired Smith list has one pair of chains at each chosen irreducible, and no other irreducibles. Any leftover degree can be inserted into the exponent of one existing linear primary. This optimization works in either physical order 2m or 2m+1.

At r=1 the worst probability is asymptotic to
```
(1−1/q) e^(−gamma) / log_q m .
```
At r≥2 it tends to a strictly positive product. In binary the worst large-order success is 0.3181100… at two random charts and 0.9539181… at eight, with the separate joining-edge read supplying P. The worst cores have many low-degree primaries, not long chains at one prime.

## Exact optimization at fixed half-degree

For any realized support p|mu, the one-trial miss probability beta_p is largest when that primary has exactly two longest chains, because beta_p=q^(-d)+(1−q^(-d)) q^(-d b_p). The necessary support budget is sum deg p≤m. For the upper extremum of misses, at fixed number of distinct primes the decreasing function w_d=q^(-d)+q^(-2d)−q^(-3d) makes the lowest-degree support optimal: replacing a chosen factor by a lower-degree unused one helps the objective and never increases cost. The admissible maximum support size is exactly the length of the indicated prefix. Adding any further affordable prime decreases success. A symplectic core with one hyperbolic pair over each primary chain realizes all these bounds simultaneously; increasing just one linear exponent fills the remaining degree without changing b_p. Such symplectic alternating operators lift to graph adjacencies under the established even or odd linear chart description.

## Uniform asymptotics and why a second chart changes the order of magnitude

For r=1 the primary success factor is exactly (1−q^(-d))(1−q^(-2d)). The product of the second factors over all monic irreducibles is 1−1/q by unique factorization. For the first factors through degree D, expand the logarithm. Since sum_(d|j) d I_d=q^j, the terms with d·k≤D sum to minus the harmonic number H_D. The omitted terms with d≤D but d·k>D are o(1): for d>D/2 sum the k≥2 geometric tails; for d≤D/2 use (k−1)d≥D/2 and I_d≤q^d/d. Thus the first product is e^(-gamma)/D times 1+o(1). The total degree through D is asymptotic to q^(D+1)/(q−1), and the unfinished next degree changes the logarithm by O(1/D), proving the claimed equivalent.

For r≥2, sum_p w_(deg p)^r converges, so the product is strictly positive. Its approach is 1+O_(q,r)(m^(1−r)/log m) relative to its limit, since the omitted degree tail is bounded by sum_(d≥D+1) q^(-(r−1)d)/d. These independent-primary extrema are for siblings over one chosen core, not for [the free-star survival path](https://github.com/eliottcassidy2000/math/blob/ee4d220b088cd099c6f03d9d4fbb1829833460c0/05-knowledge/results/hadamard_unrestricted_star_uniform_run_survival_adaptive_crt_20261212.md) or for gcds of unrelated random graph spectra.

```js
const I=[0];for(let d=1;d<=28;d++){let s=2**d;for(let j=1;j<d;j++)if(d%j===0)s-=j*I[j];I[d]=s/d;}
for(let r=2;r<=8;r++){
 let z=0;for(let d=1;d<I.length;d++){const a=2**(-d),w=a+a*a-a*a*a;z+=I[d]*Math.log1p(-(w**r));}
 console.log(r,Math.exp(z));
}
```
