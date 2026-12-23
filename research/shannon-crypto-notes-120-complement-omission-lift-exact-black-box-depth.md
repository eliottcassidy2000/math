# Complement-index lifts: exact one-shot omission depth

Source [000120](https://github.com/anthropics/crypto-notes/blob/a9d52cd52f439085d5bcb306a8c318cd258878e9/notes/000120-long-secrets-cheap-sharing/README.md) motivates using the complement size of a coalition as a distinct resource. The central result below is a finite subset-count theorem for an abstract black-box threshold composition. It is not a construction for a general access structure.

Let n named parties and authorized sets of size j. Suppose each omitted-subset chart R of cardinality h (1≤h≤N=n−j) has a component indexed by R, carried only by the parties outside R. It has the base guarantee: authorized j-sets outside R can recover its component; unauthorized sets of size≤j+δ outside R learn nothing. Combine the components by an outer threshold T=binom(N,h). Each authorized j-set has exactly T disjoint omitted subsets, so can recover at least T components.

For an unauthorized set U of size u≥j+δ+1, a component is potentially exposed only when |U\R|≥j+δ+1, equivalently |U∩R|≤u−j−δ−1. The exact number of such charts is
    B(u)=Σ_{a=0}^{u−j−δ−1} binom(u,a) binom(n−u,h−a),
with out-of-range terms zero. Thus a one-shot omission lift guarantees opacity for unauthorized sizes through j+δ+e precisely in the worst-case chart abstraction if B(j+δ+e)<T (e≥1 and the size is feasible). Necessity in this abstraction follows by allowing every chart outside its base guaranteed range to expose its whole component; sufficiency by independent chart randomness and the outer threshold property. This is a worst-case black-box criterion, not a statement that all specific base charts actually fail outside their promised range. B(u) is nondecreasing: for nested U, the event |U\R|≥j+δ+1 is monotone for each R. Consequently checking the last size checks the whole band.

## Sharp two-size obstruction at the middle layer
Take δ=0 and h≥1. For u=j+1, B(u)=binom(N−1,h)<binom(N,h)=T, so every nonzero omission size buys at least one new level.
For u=j+2,
    B=binom(N−2,h)+(j+2)binom(N−2,h−1).
Expanding T by Pascal twice yields
    T−B=binom(N−2,h−2)−j binom(N−2,h−1).
For 1≤h≤N−1 (N≥2), this is strictly positive exactly when
    h−1 > j(N−h).
For h=N it is always positive (T=1, no exposed component: any U intersects R in at least u−j positions). Thus if j≥N−2, in particular a balanced middle layer n=2j with j≥2, **no** omission size h<N can buy two levels at once in this symmetric worst-case abstraction. The only one-shot remedy is omit the entire complement, using binom(n,N) components. In contrast h=1 can be iterated, each application buys one new level using only n available components and a correspondingly changed base guarantee. This gives an exact combinatorial reason for repeated narrow complement cuts rather than assuming that a larger omitted subset cheaply covers several levels. For non-middle j, the formula quantifies precisely the minimum h for two extra levels.

A sparse or weighted subfamily of omitted sets would require comparing its named disjoint-count minimum on authorized sets to its exposure maximum on unauthorized sets. The symmetric calculation does not settle that optimization; it identifies the exact histogram barrier to beat.

## Archive connections
- [aligned-erdos-straus-factor-complement-and-frozen-edge.md](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/aligned-erdos-straus-factor-complement-and-frozen-edge.md)
- [all-same-shore-fixed-prime-relays.md](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/all-same-shore-fixed-prime-relays.md)
- [catalan-minimum-loss-subset-profiles.md](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/catalan-minimum-loss-subset-profiles.md)
The aligned Erdős–Straus frozen factor edge shows why checking one endpoint does not veto composite partners. Same-shore prime relays retain two fixed ports while moving the interior, a different conditional complement constraint. Catalan minimum-loss subset profiles preserve every subset's paid support rather than its total only. Here the disjoint-count profile on omitted subsets is exactly what pays the outer threshold, and the two-size obstruction quantifies the loss from using only a symmetric one-shot deletion. Peer layered private-page/marked omission arguments likewise distinguish iterated local repair from one large overlap. This finite counting theorem neither proves an access structure lower bound outside the stated model nor an arithmetic claim.
