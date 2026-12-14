# Counting a growing parabolic band of actual center-23 conflicts

Use the [3–4–5 tangent coordinates](https://github.com/eliottcassidy2000/math/blob/1f39cec4cf726df9974b0bf88213f71f81721426/research/square_sum_center23_pythagorean_parabolic_conflict_layer_20261214.md) for distinct physical port roots 5≤a,b≤M at center 23. Write
```
S=3a+4b, V=4a−3b, L=5z−S,   a²+b²−z²=46.
```
For **every** growing strip 1≪Y=o(M), the number of ordered conflicts with 1≤L≤Y is
```
(√2 κ + o(1)) √(MY),
κ = 2 L(1,χ_184)/(3 ζ(2)),
```
where χ_184 is the real primitive character of discriminant 184. This counts actual integer edges in one oriented geometric band, not the independence number of the whole graph. In particular even a growing sublinear band around this tangent has too few edges to give a positive-density matching by itself.

## All layers have one marked quadratic congruence

The rotated equation is V²=1150+2SL+L². Integrality of a and b is equivalent to S≡7V mod 25, and integrality of z further requires S≡−L mod 5. Eliminating S gives (V−7L)²≡1150 mod 50L; this implies V−7L=5t and the remaining congruence is t²≡46 mod 2L. The latter forces t=2u and L odd: then t²−46≡2 mod 4. Conversely for every odd L≥1 and
```
2u²≡23 mod L,     k=(2u²−23)/L,
```
the full inverse is
```
a=3k+10u+4L,   b=4k+10u+3L,   z=5k+14u+5L.
```
Direct substitution verifies the contact and the named L. Positivity and the physical window are the only remaining checks. For L=1 this is the known boundary family, with the parameter shifted by an integer. A prime dividing an allowed layer must be 23 (to exponent at most one) or an odd prime at which 46 is a nonzero square.

## Uniform count in a physical window

Let r(L) count the root classes of 2u²≡23 mod L for odd L, and set r(L)=0 for even L. For each allowed L,
```
N_L(M) = r(L) √(M/(2L)) + O(r(L)),
```
uniformly for L≤M. Indeed for |u| above a sufficiently large fixed multiple of L, all three outputs are positive with physical roots ≥5 and b>a, since b−a=(2u²−23)/L−L. Completing the square in b=8u²/L+10u+3L−92/L puts each endpoint of the upper window at ±√(ML/8)+O(L). Thus replacing the exact set by |u|≤√(ML/8) changes at most O(1) points per residue class, including the O(L) central interval, where sign, equality and lower-label issues can occur. There is no need to assume equidistribution of modular roots across L.

For odd unramified primes the local factor of the Dirichlet series for r is (1+p^(−s))/(1−p^(−s)) at split primes and 1 at inert primes. At 23 it is 1+23^(−s), and at 2 it is 1. Therefore
```
Σ r(L)/L^s = ζ(s)L(s,χ_184)/(ζ(2s)(1+2^(−s))).
```
In elementary terms, the partial sums of 1*χ_184 equal L(1,χ_184)T+O(√T) by the hyperbola decomposition and bounded character partial sums. Convolving with μ on the square indices and with the alternating powers of 2 gives
```
Σ_(L≤T) r(L) = κT + O(√T log(2T)).
```
The value κ is positive by the real quadratic class-number formula (equivalently nonvanishing and positivity of the real character L-value). Partial summation yields Σ_(L≤Y) r(L)/√L = 2κ√Y+O(log²(2Y)). The total error in the physical count is consequently O(√M log²(2Y)+Y), which is o(√(MY)) in the stated range.

The [square-sum endpoint card](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/square-sum-endpoints/README.md) distinguishes the physical root from its modular shadow. Here a single fixed layer gives a sparse parabola; keeping the layer mark reveals a quadratic-character restriction and determines how fast *the sum of those sparse parabolas* gains edges. The [periodic center-23 bound](https://github.com/eliottcassidy2000/math/blob/5cfe74ed7a315128e4f0c983a023a38f3218dee3/research/square_sum_center23_periodic_port_banks_local_global_20261214.md) and [isolated-port nonperiodic construction](https://github.com/eliottcassidy2000/math/blob/b5588740e318d61f5b618c6a2c9fdd221868c20f/research/square_sum_fixed_center_large_prime_isolated_ports_20261214.md) answer different questions.

### Exact replay

```js
const mod=(a,n)=>(a%n+n)%n;
const Lmax=100,M=450;
const A=new Set(),B=new Set();
for(let a=5;a<=M;a++)for(let b=5;b<=M;b++)if(a!==b){
 const z=Math.floor(Math.sqrt(a*a+b*b-46)),L=5*z-3*a-4*b;
 if(z*z===a*a+b*b-46&&L>0&&L<=Lmax)A.add(a+":"+b+":"+L);
}
for(let L=1;L<=Lmax;L+=2)for(let u=-2*M;u<=2*M;u++){
 const n=2*u*u-23;if(mod(n,L)!==0)continue;
 const k=n/L,a=3*k+10*u+4*L,b=4*k+10*u+3*L,z=5*k+14*u+5*L;
 if(a>=5&&a<=M&&b>=5&&b<=M&&a!==b&&z>0)B.add(a+":"+b+":"+L);
}
if(A.size!==B.size||[...A].some(x=>!B.has(x)))throw Error("mismatch");
console.log({conflicts:A.size});
```
