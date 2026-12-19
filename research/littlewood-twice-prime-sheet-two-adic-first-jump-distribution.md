# The first 2-adic Smith jump at twice-prime sheet size

For a cyclic tournament on 2p sheets, p an odd prime, keep only the antipodes tied. The [character-row split](./littlewood-frobenius-tournament-twice-odd-prime-skew-ranks.md) gives two complementary skew rows g,h on C_p. When both rows are nonzero, all p−1 nontrivial rational Fourier modes occur in both. The [odd-coordinate Fourier Smith calculation](./frobenius-tournament-twice-odd-packet-two-adic-smith.md) contributes, at each nonidentity odd root, one unit and one factor of valuation
```
2 + v_2(g(root)) + v_2(h(root)).
```
Here is an exact distribution of **which factors jump above 2** (not their subsequent valuation sizes).

Let d be the multiplicative order of 2 modulo p. Put h0=|<2,−1>| in the group of nonzero residues modulo p (equal to d if d is even, 2d otherwise), k=(p−1)/h0, and Q=2^(h0/2). There are k Frobenius-and-inversion mode blocks, each of h0 roots. Under a uniform choice of the cyclic row, conditional on full characteristic-zero skew rank 2p−2, the probability that precisely j blocks jump is
```
[ binom(k,j) 2^j (Q−2)^(k−j) − 2·1_(j=k) ] / (Q^k−2).
```
If Q^k=2 there are no full-rank rows to condition on. A jump in one block affects exactly h0 Smith factors. When <2,−1> is the full group, full-rank rows have **no** jump: all their nonunit nonzero factors have valuation exactly 2.

## Proof

Reduce g and h modulo 2. Their common signs disappear and their supports partition the nonzero difference pairs; at any nonidentity root α their values sum to 1. One vanishes exactly when g(α) is 0 or 1. This is exactly the event that the corresponding Smith factor jumps.

The support mask for g is a symmetric binary row with constant term zero. Evaluate it at one representative of every orbit under α→α² and α→α^(-1), with α a nonidentity p-th root. If d is even, inverse roots are in the same Frobenius orbit, and the symmetric value lies in the subfield of cardinal 2^(d/2). If d is odd, the inverse orbit is distinct and supplies the same value; the representative value lies in the field of cardinal 2^d. In either case there are Q possibilities. The evaluation map is injective: it determines values at all nonidentity roots, and the value at 1 is always zero because the support comes in pairs and the constant term is zero. Since X^p−1 has distinct roots in characteristic two, these evaluations determine the row. Both sides have the same cardinality Q^k=2^((p−1)/2), so the coordinate values are independent and uniform. This is a small finite Fourier exercise, not a field-discrete-log computation.

In each block two values out of Q give a jump. The only masks for which one rational character row vanishes are all-zero support (all g evaluations zero) and full nonzero support (all g evaluations one). They each jump at every block and must be removed. Every support mask has the same number of integral sign choices, giving the stated law.

For **34 sheets** (p=17), h0=8, k=2, Q=16. There are 196, 56, 2 support masks with respectively zero, eight, or sixteen higher-valuation factors at full skew rank 32, and every mask has 256 sign choices. For 14 sheets (p=7), d=3 is not full order, but adjoining inversion gives h0=6 and no jump. This is an integral statistic of the graph matrix, not an invariant of the descended Frobenius lattice.
