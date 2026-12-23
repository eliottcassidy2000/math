# Exact entropy allocation of the signed Collatz inverse word

Cycle 31/223, 000016 (hash/group implementation excluded). Continue the depth-16 inverse-fiber theorem with a clean probability model.

Fix t; choose uniformly from all legal pairs (Y,W) where Y is an endpoint residue mod3^t, and W a reverse shortcut word of length t with even/odd inverse moves. Legality is existence of a positive representative for the entire inverse word; it is a ternary residue condition, not a claim of a uniformly random actual integer trajectory.

A word with h odd moves is legal on exactly one residue class mod3^h: after h odd moves the reverse expression is (2^jY-C)/3^h, and an additional odd legality test chooses one unique lift mod3^(h+1), since 2 is a unit. Thus each word has exactly 3^(t-h) endpoint residues. There are 4^t legal pairs.

## Exact entropy identity
W is precisely t independent Bernoulli(1/4) marks: P(W=w)=3^(t-h)/4^t. Conditional on W, Y is uniform on its legal residue class of size 3^(t-h). Let U denote uniform Y modulo3^t, and use bit entropies. Then
 I(W;Y)+D_KL(P_Y||U)=(t/4) log2 3.
Proof: H(Y|W)=3t log2(3)/4, so I=H(Y)-that. KL to uniform is t log2(3)-H(Y). Add. No approximation.

On the other hand H(W|Y)=E_{size-biased Y} log2 B_t(Y), where B_t is the actual inverse count. The size-biased mass of Y is B_t(Y)/4^t. Thus KL=E log B_t-t log2(4/3), and I=t h_2(1/4)-E log B_t. The exact depth16 result M_16=266 gives, asymptotically,
 0.307822... <= I(W;Y)/t <= 0.396240... ,
using log2(4/3)<=liminf E log B_t/t and limsup E log B_t/t<=log2(266)/16. The lower decimal is h2(1/4)-log2(266)/16=0.30782297..., upper (log2 3)/4=0.396240625. This isolates itinerary entropy from concentration of inverse endpoints, rather than equating them.

## The first odd step reads the signed rail
Choose rail R=+/- fair, then a legal pair on that rail uniformly. W is still independent of R and Bernoulli(1/4). For words with first odd inverse after j even moves, the condition is 2^jY≡2 mod3 on plus and ≡1 mod3 on minus. So given W and Y, the rail bit is exactly determined if W contains any odd move, completely undetermined otherwise. Consequently
 H(R|W,Y)=(3/4)^t, I(R;W,Y)=1-(3/4)^t.
The same word has no legal endpoints shared by the two rails unless all even. This is exact named two-shore preservation, not evidence that their positive orbits converge the same way.

Conditional raw inverse mean on residue classes 0,1,2 for plus is 1, mu1,mu2, where
 mu1+mu2=3(4/3)^t-1,
 mu2-mu1=(3/7)[(4/3)^t-(-1)^t].
Indeed mu1(t)=mu2(t-1), mu2(t)=mu1(t-1)+(4/3)^(t-1), starting mu1(0)=mu2(0)=1. Minus swaps them. The odd/even oscillation persists in the exact difference even as the two means scale.

## Archive joins
- [September dip-spectrum entropy](https://github.com/eliottcassidy2000/math/commit/ff9c6831fa5de8282d4aa9162ee7df154fba6788): forward thin-divergence entropy concerns a different sampling measure; the inverse size-biased model uses Bernoulli 1/4, not a fair forward parity tape.
- [Named inverse tape square exclusions](https://github.com/eliottcassidy2000/math/commit/554977f573cc8770a3887c043b37272e9f1e7fa1): a fixed word carries an exact affine residue before any height estimate.
- [September two signed-sheet invariant sets](https://github.com/eliottcassidy2000/math/commit/884d207c9b12a72b4044b656cfb5f63df8ca3a06): the explicit failure of arbitrary sign-strategy extrapolation motivates keeping the rail bit separate.
- Peer's nearest score-fiber list counts: base read and residual list entropy are distinct costs, here separated by an exact information identity. No integer descent proof.
