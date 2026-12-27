# Nine spectator sites are necessary in the fixed two-port spine scaffold

Take the two eight-site tournaments A and B from the [full color/packing marginal collision](https://github.com/eliottcassidy2000/each-problem/commit/a98b8b9beab45568fdbe0632dbc3c41a0d42b04b). Their full F and I agree. Mark occupied sites by z and cycle count by x, so the difference in their joint packing polynomials is x z^5(2−xz)(1−z²).

Use a one-apex increasing spine consisting of these two uniform module ports plus m singleton spectators. Each port or spectator has a fixed contact bit, 1 when the apex beats it and 0 otherwise. Compare the two tournaments that exchange the contents of the named ports, not their contact bits. **In this fixed grammar, the first strong equal-F, equal-I pair with a different joint polynomial occurs at m=9, giving order 26.** Both port orders and all four choices of port contact bits are covered (we name the earlier port A for the search). This is not a minimum over general strongly connected tournaments.

## A two-number balance test

For a port i, omit the other port and let W_i(z) count spectator sets used in apex cycles touching i, with z marking how many spectators are used. A cycle through the apex follows a forward chain from a 1 to a 0. For every such interval containing the retained port, give the two fixed endpoints weight z and every intervening optional spectator weight 1+z. Do not weight the port itself. If it is an endpoint the term is z(1+z)^(distance−1); if it is interior the term is z²(1+z)^(distance−2). The port is always occupied in this test. This counts spectator sets uniquely because their first and last occupied sites determine the interval.

No-apex cycles stay in individual modules, so their packings are symmetric under exchange. A cycle through the apex using both modules has a product of their two nonempty path-plus-complement-pack profiles; exchanging the factors does not change it. For a cycle using exactly one port, its parity condition is that the total used spine size, excluding the apex, is even. The difference of ordinary packing polynomials is therefore
```text
ΔI_out(x) = (x/2) [D(1) ΔT_+(x) + D(−1) ΔT_−(x)],  D = W_A−W_B.
```
The path-plus-pack transforms on a module sum H(U) times I of its complement over nonempty subsets U, weighted by (+1)^|U| or (−1)^|U|. By expanding H into [odd-cycle packs](https://arxiv.org/abs/2307.05569), their difference on these twins is ΔT_+=12−3x² and ΔT_−=(x−2)². For the plus row each leftover site has two choices and each packed odd cycle has weight x+2; for the minus row every leftover site cancels and the packed odd cycles have weight x−2. The contributions from empty U subtract the same I. The two displayed polynomials are linearly independent. Hence **full I equality iff D(1)=D(−1)=0**. Full F equality always follows from equality of the module cover profiles and uniform substitution. If D is identically zero, the joint packing polynomials agree too: carry the occupied-site marker in the same solo-port product.

## Shortest scaffold and replay

The scaffold `101A100B000`, with contact bits A=0 and B=1, has D(z)=−z+z³. Both outputs are strong, since the apex reaches the first site and is reached by the last, and every spine arc between blocks points forward. The difference of the modules' induced Hamilton-path size enumerators is 4z^5+8z^6, found by choosing all contraction cycles in the selected path and summing its free vertices. Multiplying this by D, taking the even-exponent part for the spine and inserting the apex gives the single-odd-cycle difference −4z^7+4z^9. Thus the joint polynomial really differs. This is a second minimal scaffold besides the peer's `100A0001B10`, whose two signed port weights already balance before any padding.

For reproducibility, loop positions 0≤p<q<m+2, the 2^m spectator words and the four port-bit choices. Strongness is equivalent to first bit 1 and last bit 0: otherwise the first block has no exterior entrance or the last has no exterior exit. Delete the opposite port and use the interval rule above for W. The resulting counts are:

| m | Strong scaffolds | D(1)=D(−1)=0 | Balanced but D nonzero |
|---:|---:|---:|---:|
| 0 | 1 | 1 | 0 |
| 1 | 6 | 2 | 0 |
| 2 | 24 | 14 | 0 |
| 3 | 80 | 24 | 0 |
| 4 | 240 | 86 | 0 |
| 5 | 672 | 160 | 0 |
| 6 | 1792 | 450 | 0 |
| 7 | 4608 | 896 | 0 |
| 8 | 11520 | 2226 | 0 |
| 9 | 28160 | 4616 | 6 |

Related archive: [physical signed cycle endpoints](https://github.com/eliottcassidy2000/math/blob/a65e152f029df8e27e130df5f88d19cc7e73f83a/05-knowledge/results/chanpak_long_cycle_and_transfer_20261114/CYCLE_DIGIT_GAP.md), [double-wheel endpoint parity](https://github.com/eliottcassidy2000/math/blob/a65e152f029df8e27e130df5f88d19cc7e73f83a/research/erdos151-double-wheel-ribbon-parity-selector.md), [S195's external types](https://github.com/eliottcassidy2000/math/blob/a65e152f029df8e27e130df5f88d19cc7e73f83a/session195/pathcover-algebra/PROOF.md).
