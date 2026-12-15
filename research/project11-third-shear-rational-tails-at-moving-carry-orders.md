# Prime-independent rational tails at the moving third-shear carry orders

The [Teichmüller third-frame spectrum](https://github.com/eliottcassidy2000/math/blob/b0fc51097f35bc1710ceeaa7489e4c6bf7edb79d/research/project11-teichmuller-third-frame-exact-long-jet-rank.md) separates the normalized Witt carry coordinates C_i of [z]−[1] mod p. Their differences D_i=C_(i+1)−C_i start at prime-dependent orders. This note gives a *whole rational jet after factoring out each such order*, not just its leading coefficient. It is a common frame for these explicit restricted carry contrasts, not a global integral pivot.

Write formal rational series
```
L = log(1−z),   U = −L/z,   B = log(U),
J = (L+B)/z,   K = (1/2+B/L)/z,   R = z/L.
```
The divisions are formal and legal: U has constant 1, L has a simple zero, and (1/2+B/L) has zero constant. For p≥5 and 1≤W≤p−3, on the normalized third frame:
```
D_1 / z^(p+1)                   ≡ J                 mod (p,z^W),
D_i / z^(2p+1+(i−2)(p−1))       ≡ R^(i−2) K         mod (p,z^W),  i≥2,
```
where the second assertion concerns indices whose displayed order plus W is ≤p². Division here means taking the tail of the polynomial *after reduction mod p*. The short initial rational coefficient packets have no p denominators in the displayed range. In particular J(0)=−1/2, K(0)=1/24, and R(0)=−1. For each fixed list of layer indices and a fixed width, all good primes recover exactly the very same coefficient packets, with **only the marked degree shift moving**.

## Proof

Use the notation B_n for the rational raw contribution in the [long-jet proof](https://github.com/eliottcassidy2000/math/blob/b0fc51097f35bc1710ceeaa7489e4c6bf7edb79d/research/project11-teichmuller-third-frame-exact-long-jet-rank.md): below z^(p²), C_n=B_n−C_(n−1)^p/p for n≥2. At positive offset r<p the coefficient of z^(p+r) in B_2 is −1/r modulo p, hence these offset coefficients give L(z). For all needed positive offsets, the other term C_1^p/p, divided by z^p, gives −log(U): C_1/z≡−U and the positive-degree part of (1+a)^p/p through degrees <p reduces to log(1+a), since binom(p,j)/p≡(−1)^(j−1)/j and a has no constant. The pole in the constant term cancels in C_2, as previously shown at order p. Thus D_1/z^p has positive-degree part L+B, proving the first assertion.

For D_2, at offset 0 after degree 2p, B_3−B_2 contributes exactly −1/2 mod p; at positive offsets <p its coefficients vanish, by the binomial calculation. In (C_2^p−C_1^p)/p only its linear term C_1^(p−1)D_1 contributes through this window: a second D_1 has order giving at least 3p, while p-multiple coefficient changes can be discarded before the divided p-th power. Divide by z^(2p). Modulo short powers of z, (C_1/z)^(p−1)=−z/L=−R, since the p-th power of this unit truncates to its constant −1. So the resulting series for D_2/z^(2p) is −1/2+R J=1/2+B/L. Its constant is zero. Divide off z to obtain K.

For i≥3 the raw difference B_(i+1)−B_i vanishes throughout the range <p². The same one-linear-term computation multiplies the normalized residual jet by R, moving its absolute order by p−1. The higher terms are out of range because the previous difference already starts at order at least 2p+1. The assumption W≤p−3 pays for the at most two offset divisions in the initial formulas and the shorter common logarithmic truncation. This proves the claimed rational packet.

## Source interface

In [the actual third shear](https://github.com/Deicyde/alpoge-dec14/blob/e4d4ff2f8631c051f6ddfc27bb8e47996bd4ff92/Arithmetic/project-11/src/P/M57832.lean#L19-L23), the division-free marked contrast is X_(i+1)−Y₀^(p^(i+1)−p^i)X_i and the normalized parameter is z=U₀^e V₀/Y₀. [The slot-cost audit](https://github.com/eliottcassidy2000/absolute-shtuka/blob/092655786fe6ef99f789c242424c369d55e9d170/sources/project11-third-shear-long-jet-marked-carry-contrasts.md) shows why the rational coordinate frame must carry its moving monomial shift and its two-axis budget. Merely reducing all high carries to L loses the actual distinct rows; retaining these reindexed jets repairs that loss on this chart. No conclusion for nonzero Witt increments, products longer than this window, or the released capped membership follows without further comparison.
