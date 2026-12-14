# Near the Type II cubic cutoff, one full-factor lane has elliptic finiteness

In the fixed +1 Type II prefix, let a nonboundary cubic terminal have D=q³, prime base q, and t=m−q≥2. Write d=(t³−1)/m>0, the integer displacement parameter of the [near-cutoff sieve](https://github.com/eliottcassidy2000/math/blob/f3c4daa895a60f31d5b1cc52b7eef832bc82f4d3/research/erdos_straus_isolated_cubic_cutoff_near_edge_polynomial_lanes_erdos_20261214.md). **For every fixed d there are only finitely many terminals that admit a pair with ac=Y and a+c=2q.** Hence every bounded positive normalized cutoff-deficit band has only finitely many terminals in this factor-pair lane, not merely the earlier sieve upper bound on candidates. The proof gives a literal elliptic trace relation, with the displacement and the actual two summands recoverable. It does not cover larger sums or proper-factor witnesses.

## The transfer is an integral-point map, not a comparison of counts

Write (a,c)=(q−u,q+u), so u≥0 is integral. Since (q+t)(q²−tq+t²)=q³+t³, polynomial division gives Y=q²−tq+t²−d. Therefore
```
                 d u² = (t²−d)²−t.
```
The earlier near-edge proof used this equation to rule out all large t when d is a square. For general d, work in the fixed field K=Q(sqrt(d)), set A=t²−d and W=sqrt(d)u, and map to
```
            X=2(A+W),   V=2tX−1.
```
Then X is nonzero (because (A+W)(A−W)=t>0) and
```
                         V²=X³+4dX²+1 =: E_d .
```
Indeed A=X/4+t/X, which gives the equation after multiplication. Conversely the original reads on any image point are t=(V+1)/(2X), W=X/2−t²+d, with u=W/sqrt(d). Thus this is injective on the possible (t,u), not merely a map of numerical invariants.

Both coordinates are algebraic integers in K. The cubic on the right has no multiple root: its derivative can only vanish at 0 or −8d/3, where its values are 1 and 1+256d³/27, respectively. Hence E_d is an elliptic curve (with the usual rational point at infinity). [Siegel's theorem on integral points](https://link.springer.com/book/10.1007/978-88-7642-520-2), applied over the fixed number field K, gives finitely many such (X,V) and therefore finitely many t. In a bounded positive band of ( (m−1)³−D )/(m−1)^(7/3), the [displacement theorem](https://github.com/eliottcassidy2000/math/blob/f3c4daa895a60f31d5b1cc52b7eef832bc82f4d3/research/erdos_straus_isolated_cubic_cutoff_near_edge_polynomial_lanes_erdos_20261214.md) restricts d to a finite set, after finitely many small m. Thus the finiteness holds in the whole band for the stipulated witnesses. The argument does not give a search cutoff for general nonsquare d.

For nonsquare d, conjugation σ interchanges the two mapped abscissas X=2(A+W) and X^σ=2(A−W). The line V=2tX−1 meets E_d at these two points and (0,−1), counting tangencies. In the elliptic group law the trace is therefore **P+P^σ=(0,1)**, not zero. That marked translation is exactly what would disappear if one retained only the square relation. It is analogous to the [separately marked reads of elliptic cuffs](https://github.com/eliottcassidy2000/math/blob/f14076d184e6ffa0c631aa4c773aacae4a7ff978/05-knowledge/results/weil_elliptic_marked_pants_roth_triangle_removal_20261211.md), but the map here is the literal secant on E_d, with its distinguished rational point. If d is square, the original factorization gives an elementary explicit restriction: t²≤d+t, since otherwise the positive factors A±W have product t while A+W>t.

## Two actual compatible nonboundary rows

For (d,t,u)=(28,9,10): (m,q,Y)=(26,17,189), with pair (7,27). The first q²-multiple in the progression is q³, since its least multiplier is q, and the earlier modulus 3q is indeed 26·2−1. Thus g=17, and 7+27=34. For (d,t,u)=(52,9,4): (m,q,Y)=(14,5,9), with pair (1,9) and g=5. Here a direct check of v=1,…,8 gives the overlap and prefix; a prime witness is p=3644200995795361 with
```
p ≡ 1 (mod 75920854079070),   p ≡ 111 (mod 125),
14/p = 1/262382471697266 + 1/32797808962158249
       + 1/8605570181745823929461512647234.
```
Trial division through the square root and exact reciprocal cross multiplication verify the prime and identity. The fixed-prefix criterion excludes all earlier Type II rows. For d=52 the mapped elliptic point is (58+16 sqrt(13), 1043+288 sqrt(13)) and its conjugate gives the same t=9.

An exact sieve on 1≤d≤128, 2≤t≤2400 tested 20,392 pairs with d|(t³−1); the displayed examples were the only hits after the positive, prime-base, and coprime-pair checks. This is a finite replay, not a complete list of integral points or a proof for other factor-pair branches. Neither instance solves the unrestricted Erdős–Straus conjecture.
