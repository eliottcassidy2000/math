# The live-repair span forces a later three-loss plateau

Apply the [live-repair-coordinate span floor](https://github.com/eliottcassidy2000/math/blob/11b9555814705344daa95007816f772f83fc2a6e/research/heraclitus_gilbreath_three_loss_live_repair_coordinates_20261215.md) to the [earlier explicit endpoint transfer](https://github.com/eliottcassidy2000/math/blob/6b9190527e3dd79244970b3f9374760aae27294b/research/gilbreath-three-loss-updated-chebyshev-and-rh-location.md). The hypothetical odd three-loss block has L=345744867380 consecutive gaps and span at least S=155216000000000000000000. Its **upper endpoint exceeds 3.60833·10^34** unconditionally, and its **lower endpoint exceeds 3.60832999998·10^34**. Under RH only, its upper endpoint exceeds **5.4·10^40**.

The earlier proof already puts both endpoints above exp(79), where [Fiori–Kadiri–Swidinsky Table 3](https://arxiv.org/pdf/2206.12557#page=17) gives |θ(x)−x|≤εx with ε=2.1508·10^−12. Write A,B for the starting and ending primes. As no primes in the span are omitted,
```
θ(B)−θ(A) ≤ L log B,
B−A ≤ 2εB+L log B,
A ≥ ((1−ε)B−L log B)/(1+ε).
```
At X=3.60833·10^34 we have log X<80; the second inequality contradicts the span floor if B≤X. The monotone right-hand side of the third then gives A>X−2·10^23, with the start inequality checked below.

**Conditional arithmetic.** [Lee–Nosal](https://arxiv.org/abs/2312.05628) give under RH the bound √x·log x(log x−log log x)/(8π) for the θ error for x≥2657. The bound is increasing throughout the endpoints' range, so when testing B≤Y=5.4·10^40 evaluate both errors at Y, rather than combining upper and lower logarithms evaluated at different endpoints. Then √Y<2.324·10^20, 93<log Y<93.8, and log log Y>4.5. The doubled error plus 94L is strictly less than S. The computation uses 2.7182818<e<2.7182819 and π>3.1415; all endpoint comparisons are integer inequalities.

```js
const L=345744867380n,S=155216n*10n**18n;
const B=360833n*10n**29n,C=B-2n*10n**23n,N=10n**16n,E=21508n;
const Y=54n*10n**39n,U=27182819n,D=10000000n,V=27182818n;
if(!(V**80n>D**80n*B &&
     2n*E*B+80n*L*N<S*N &&
     (N-E)*B-80n*L*N>(N+E)*C &&
     U**93n<D**93n*Y &&
     V**469n>D**469n*Y**5n &&
     U**9n<D**9n*93n**2n &&
     2324n**2n*10n**34n>Y &&
     2324n*10n**17n*938n*893n*10000n+94n*L*4n*31415n*100n <
       S*4n*31415n*100n)) throw Error("location certificate");
```

The result is a location restriction on one possible first-failure route, not a stronger span estimate and not a Gilbreath verification up to either endpoint.
