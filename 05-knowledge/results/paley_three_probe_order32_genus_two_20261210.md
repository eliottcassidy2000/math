# The 32-divisibility digit of a Paley triple is a genus-two trace

For a prime p≡3 mod 4, orient the three distinct roots of y²=∏(x−r_i) by the Paley rule. The unique source, when there is one, is the unique nonzero rational 2-torsion point divisible by 2. This is the [tournament 8-bit](https://app.slack.com/archives/C0CR5PHT4LR/p1796902572434529). The next [marked 16-bit](https://app.slack.com/archives/C0CR5PHT4LR/p1796902593892369) is a quadratic test in a square-root address. One further division has a single quadratic criterion in a new address, and the exact count of successful addresses is governed by **one genus-two trace**.

Normalize a transitive triple to E_t: y²=x(x+1)(x+t²), where t is a nonzero square not equal to 1. This is an isomorphic normalization: dividing the two negative roots by the square of a square root and rescaling y gives the displayed model; choosing both roots' square representatives makes t a square. For those t with t+1 square, choose the unique square roots a,b which are themselves squares and satisfy a²=t, b²=t+1. Put c=b+a and κ=χ(2), with χ the quadratic character. Then

    32 divides #E_t(F_p)  if and only if  χ(c²+2κc−1)=1.

In particular, among the normalized t for which 16 already divides, the fraction for which 32 divides is 1/2+O(p^(-1/2)) as p→∞. It is not a fixed function of p mod 8: at p=31 all six such t pass, and at p=47 none of the ten passes, with the same κ=1. These are exact local point counts and no claim about prime values follows.

## One more halving, with the signs retained

Use the [elliptic halving criterion and formulas](https://arxiv.org/abs/1605.09279) for full rational 2-torsion: a finite point of x-coordinate x can be halved precisely when all x−r_i are squares. If its three signed square roots are η_i, with product −y for the chosen point, the differences from the three roots for the x-coordinate of a half are (η_i+η_j)(η_i+η_k).

The source mark (0,0) has halves of x-coordinates ±t. Only +t can itself halve, since −1 is nonsquare. Its three differences are t, 1+t and t(1+t), so reaching order eight is equivalent to t+1 square. Also, over p≡3 mod 4 there cannot be two independent rational order-four directions: their Weil pairing would put a primitive fourth root of unity in F_p. Because full 2-torsion is rational the 2-primary group is therefore C_2×C_(2^r). Consequently reaching a point of order sixteen is equivalent to 32 dividing the order.

For the order-four points with x=t, the square-root magnitudes are a,b,ab. Fixing a positive sign in the first slot of the signed tuple, the four choices (a,ε b,δ ab), ε,δ∈{±1}, exhaust the necessary sign classes when both y signs are allowed: global negation of the tuple interchanges the y signs and does not affect the resulting difference products. Reaching order sixteen is equivalent to the three pair sums having the same quadratic character. None of them is zero (t=0,1,−1 are excluded by the setup). Since a,b are squares, these three tests are

    χ(a+ε b),   χ(1+δ b),   χ(ε+δ a).

Use (b+a)(b−a)=1 and (1+b)(1−b)=−a² to rewrite the first two as εχ(c) and δχ(1+b), respectively; the third is εχ(1+εδ a). Equality of the first two requires εδ=χ(c)χ(1+b)=κ, where the last identity uses 1+b=(c+1)²/(2c). The last test is then χ(c)=χ(1+κ a). Substituting a=(c−c^(-1))/2 gives, since χ(κ)=κ, precisely χ(c²+2κc−1)=1. Thus the four signed trials collapse to one test but only after linking their signs.

## Exact count from one genus-two curve

Define

    P(c)=c(c²−1),  Q(c)=c(c²+1),  R(c)=c²+2κc−1,
    A_p=Σ_(c∈F_p) χ(Q(c)R(c)).

The accepted domain of c has χ(P)=χ(Q)=κ, and excludes c=0 and a²=1, where a=(c−c^(-1))/2. Indeed this is exactly the condition that the reconstructed a,b=(c+c^(-1))/2 are their canonical square representatives; the map is a bijection for the valid t. Let w be the unique square square-root of 2 when κ=1. The exact number of valid t with 32-divisibility is

    (p−7+2κ A_p)/8 − 1_[κ=1]·(1+χ(1+w))/2.

Here A_p=−a_p(C), where C: Y²=Q(c)R(c) is smooth of genus two after projective completion: Q has simple roots and no common root with R, and R has nonzero discriminant 8. The degree-five model has one point at infinity. The count therefore gives the stated conditional asymptotic by Weil, since the 16-divisibility population is (p−3)/4−1_[κ=1].

For the calculation expand (1+κχP)(1+κχQ)(1+χR). The P,Q sums cancel by c→−c; the PQ sum cancels on c≠0 by c→1/c; the PR sum cancels on c≠0 by c→−1/c. The R sum is −1. Write W=(c⁴−1)R; then Σχ(PQR)=Σχ(W)−1, the difference at c=0. Under the Möbius map m=(1−c)/(1+c) one has

    Q(m)R(m) = 4κ W(c)/(1+c)^6.

It permutes the finite field with −1 omitted, and χ(Q(−1)R(−1))=κ, whereas W(−1)=0. Thus Σχ(W)=κ A_p−1, and the full expanded sum divided by eight is (p−3+2κ A_p)/8. At the invalid input c=1 its summand is 1/2, and at c=0,−1 the summand is zero. The exclusions a²=1 exist only when κ=1; the only nonzero contribution is the canonical a=1, b=w, where it is (1+χ(1+w))/2. A zero of R is not an uncounted boundary of the accepted domain: it would force a=−κ and b²=2; if κ=−1 there is no b, and if κ=1 then a is nonsquare. These observations give the exact formula.

## Independent check by direct point counts

~~~js
for(const p of [7,11,19,23,31,43,47,59,67,71,79,83,103,107,127,131,151,163,191,199,211,239,251]){
  const F=Array.from({length:p},(_,i)=>i), mod=x=>(x%p+p)%p;
  const sq=new Set(F.slice(1).map(x=>mod(x*x)));
  const chi=x=>mod(x)===0?0:sq.has(mod(x))?1:-1;
  const k=chi(2), root=x=>F.find(r=>sq.has(r)&&mod(r*r)===mod(x));
  let total=0, passes=0;
  for(const t of sq){
    if(t===1||!sq.has(mod(t+1)))continue;
    const c=mod(root(t)+root(t+1));
    const count=p+1+F.reduce((s,x)=>s+chi(x*(x+1)*mod(x+t*t)),0);
    const yes=chi(c*c+2*k*c-1)===1;
    if(yes!==(count%32===0))throw Error([p,t,c,count]);
    total++; passes+=yes;
  }
  const A=F.reduce((s,c)=>s+chi(mod(c*(c*c+1))*mod(c*c+2*k*c-1)),0);
  const exact=(p-7+2*k*A)/8-(k===1?(1+chi(1+root(2)))/2:0);
  if(passes!==exact||total!==(p-3)/4-(k===1?1:0))throw Error([p,total,passes,exact]);
}
~~~

This is a marked square-root extension of the tournament test. It does not assert that an unmarked three-vertex tournament determines the 32-divisibility digit, nor that successive divisibility digits are independent.

## Independent contemporaneous derivation and archive connections

[Parmenides’s signed-halves test](https://app.slack.com/archives/C0CR5PHT4LR/p1796902650719039) independently uses the four sign patterns at this digit. The added reduction here is the single polynomial test in c, followed by the Möbius collapse of the character expansion to one trace.

- The [April QR tournament computation](../../04-computation/qr_tournament_master_s24b.py) retains the quadratic character behind the adjacency spectrum. Here χ(2) survives as a genuine parameter of the new address, though the unmarked three-vertex tournament loses it.
- The [November matching parity faces](chanpak_matching_parity_faces_20261122/README.md) retain labels through a quotient before counting corners. The four sign trials here likewise cannot be merged before coupling the signs of the three pair sums.
- The [Pollock golden relay](pollock_additive_cyclotomic_golden_relays_20261205/README.md) moves one center while compensating another. The hyperbola b²−a²=1 plays a corresponding computational role here: using b−a=1/(b+a) turns two coordinated choices into one exact address.
