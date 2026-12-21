# Recovering a Fermat ruling extension orbit from its abstract Smith group

The [marked ruling-extension construction](https://github.com/eliottcassidy2000/math/blob/0c11455d46a7ebbaa1bf973d0749b4625fb7e411/research/weil-hodge-fermat-any-ruling-extension-optimal-degree.md) produces E=(Z ⊕ T)/<(g,t)> with old torsion T, positive free degree g, and a marked extension label in T/gT. The literal label generally cannot be recovered after forgetting the named elements of T. But there is a sharp converse:

**Knowing the two abstract groups T and E determines the label in T/gT up to Aut(T).** Thus it determines the extension up to an automorphism of the old subgroup (and with the cyclic quotient generator fixed). No data from adjoining further multiples of the ruling are required. This is compatible with the [all-multiple Smith law](https://github.com/eliottcassidy2000/math/blob/16a8b56e01ad0e8695437dbd777443c343a94f87/research/shannon-hodge-fermat-ruling-all-multiple-smith-and-marked-loss.md); it is an inverse statement.

## Decoder

Work one prime at a time. Write a=v_p(g) and T_p=direct sum of Z/p^n. The unit part of g is absorbed by rescaling the free generator over Z_p, leaving relation (p^a,t). For k≥0 form the sequence
```
F(k) = k + log_p |T_p / p^k T_p| − log_p |E_p / p^k E_p|.
```
At each transition from a rise to a flat step, that is F(k)=F(k−1)+1 and F(k+1)=F(k), keep the pair
```
(v,b) = (k−F(k), F(k)).
```
The orbit has a representative with exactly one nonzero marked coordinate p^v in a summand of size p^(v+b) for each such pair. Set all the other coordinates to zero.

## Proof

Reduce the one-relation presentation modulo p^k. The order of the relation vector is the larger of the orders on the free coordinate and on the torsion coordinates. If v_i is the valuation of a coordinate of t in its summand of length n_i (use v_i=n_i for zero), then
```
F(k) = max(0, k−a, max_i (min(k,n_i)−v_i)).
```
First discard coordinates with v_i≥a, which vanish in T/p^aT and never affect the maximum. Write b_i=n_i−v_i. A coordinate (v_i,b_i) may be removed whenever another has valuation at most v_i and residual order at least b_i. Indeed a homomorphism from that other cyclic summand to this one can send its marked value to the target marked value; subtract it via an invertible off-diagonal shear. The two inequalities are exactly the condition that such a homomorphism exists, whether the source summand is longer or shorter. Repeated identical pairs can also be removed by this shear. Normalize the remaining generators by units. The undominated pairs have v and b both strictly increasing.

Each remaining contribution to F(k) climbs with slope one until k=n_i=v_i+b_i, then is flat. Its corner must be visible: earlier pairs have strictly smaller plateaux, later pairs have strictly larger starting valuation, and k−a stays below it at k=n_i because v_i<a. Integer strictness leaves a flat step at k=n_i+1. Conversely any rise immediately followed by a flat step must be the corner of one of the surviving clipped lines: a winning line which did not flatten would rise again, and a previously flat line cannot explain the rise. Thus the decoder recovers exactly the normal form. Taking the direct product over primes proves the assertion. The degree g is itself recoverable as |E|/|T|.

For example g=8, T=C4 × C16 and t=(1,2) give E=C8 × C64. Its corners yield pairs (0,2) and (1,3), recovering the original orbit even though neither coordinate generator is named. If one starts instead from the abstract group after adjoining the ruling *difference*, apply the decoder with free degree 2g; it then recovers the orbit of 2t, not necessarily the orbit of t. The known doubling loss still matters.

This classifies a cyclic extension read on a complex Fermat model; it does not identify particular labeled cycles or lift the pinned Hodge residue.
