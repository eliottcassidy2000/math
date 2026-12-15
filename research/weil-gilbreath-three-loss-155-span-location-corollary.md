# Location corollary of the 155-sextillion three-loss span certificate

For the hypothetical odd three-loss route only, the actual-prime plateau ends above **3.608331782871 · 10³⁴** and starts above **3.60833178285 · 10³⁴**, unconditionally. Under RH only, its upper endpoint exceeds **5.28 · 10⁴⁰**. Nothing here verifies Gilbreath outside this route.

Combine [the improved span floor](https://github.com/eliottcassidy2000/math/blob/11b9555814705344daa95007816f772f83fc2a6e/research/heraclitus_gilbreath_three_loss_live_repair_coordinates_20261215.md), T=155216000000000000000000, with the already established [bootstrap](https://github.com/eliottcassidy2000/math/blob/6b9190527e3dd79244970b3f9374760aae27294b/research/gilbreath-three-loss-updated-chebyshev-and-rh-location.md) putting both endpoints above exp(79). Write a,b for the endpoints and S=b−a, and L=345744867380 for the gap count. Since these are consecutive primes, θ(b)−θ(a)≤L log b. From Fiori, Kadiri and Swidinsky's [Table 3 at log x₀=79](https://arxiv.org/pdf/2206.12557#page=17), the absolute error at x is at most εx, ε=2.1508·10⁻¹². Keep the exact occurrence of a=b−S to get

    (1+ε)S ≤ 2ε b + L log b,
    (1+ε)a ≥ (1−ε)b − L log b.

The first excludes b≤X=3.608331782871·10³⁴ by taking log X<80. The right side of the second increases for b≥X; evaluate it with b=X and log X<80 to get the stated lower bound on a. Compared with just discarding the positive εS term, the retained term slightly improves the exact location floor.

For the conditional statement separately, use [Lee and Nosal](https://doi.org/10.1016/j.jnt.2025.12.003). If b≤Y=5.28·10⁴⁰, both endpoints have square roots <2.3·10²⁰, logarithms <94 and log-logarithms >4. Their combined θ error is bounded above by 2.3·10²⁰·94·90/(4π). Adding 94L is still smaller than T. The elementary constants below use 2.718<e<2.72 and π>3.14.

```js
const T=155216000000000000000000n,L=345744867380n,B=10n**16n,A=21508n;
const X=3608331782871n*10n**22n,C=360833178285n*10n**23n;
if(2718n**80n<=1000n**80n*X)throw "log";
if(2n*A*X+80n*L*B >= (B+A)*T)throw "span";
if((B-A)*X-80n*L*B <= (B+A)*C)throw "start";
const Y=528n*10n**38n;
if(2718n**94n<=1000n**94n*Y)throw "RH log";
if(272n**4n>=79n*100n**4n)throw "RH lower log";
if(100n*23n*10n**19n*94n*90n+1256n*94n*L>=1256n*T)throw "RH span";
```
