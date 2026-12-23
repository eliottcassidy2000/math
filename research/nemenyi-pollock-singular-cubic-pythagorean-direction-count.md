# All singular ternary Pollock target counts by Pythagorean projection

Standalone pure mathematics pass 000060; no security source methods used. Completes the finite-field first-digit geometry left open by the smooth two-cubic theorem.

## The theorem
Let p≥5, a≠0, F=x³+ax, and 3c²=−a. A singular target lies in F_p only when c lies in F_p, since the four critical values are distinct nonzero multiples of c. For such t write T_p=p+1−#{x³+y³+z³=0 in P²(F_p)}. Then
 N_3(t)=p²+p(M−1)+T_p,
where:
* t=±F(c) (three-node case): M=3+χ(−2).
* t=±3F(c) (one-node case): M=6 if the cubic U³+aU−t splits completely over F_p, M=0 otherwise.
These formulas apply over every finite extension. Along extensions of a three-node target the M-clock has period at most 2; one-node period is the splitting degree of the displayed cubic (1,2,3). They cover the remaining targets excluded from the smooth 27-line formula.

## Elementary nodal projection
Translate a rational node to the affine origin. The equation becomes the sum of a nondegenerate quadratic form (times a nonzero scalar) and a homogeneous cubic, Q(d)+C(d)=0. Along each projective direction d, the nonzero scalar λ satisfies Q(d)+λ C(d)=0. There is one solution when Q,C are both nonzero, zero when just one vanishes, and p−1 when both vanish. Including the origin yields
  1+#P²−#{Q=0}−#{C=0}+pI = p²−p+T_p+pI,
where I counts simultaneous quadratic and cubic zero directions, using the rational-point count p+1 of a smooth conic. Thus M=I, with no appeal to the smooth line theory.

## Three nodes: literal Pythagorean parameterization
For t=F(c), pick node (c,c,−c); then Q up to scalar is d1²+d2²−d3², C=d1³+d2³+d3³. Parameterize the conic by
 (d1,d2,d3)=(2uv,u²−v²,u²+v²), [u:v]∈P¹.
This is a bijective conic parameterization over p odd. Substituting in the cubic gives
 C=2u²(u+v)²(u²−2uv+3v²).
Hence two fixed rational directions u=0 and u=−v, plus 1+χ(−2) distinct additional directions from the quadratic discriminant −8. They do not collide at p≥5. So M=3+χ(−2). The other sign follows by negating all coordinates.

## One node: two cubic root parameterizations
At t=3F(c), translate (c,c,c). Now Q=Σd_i², C=Σd_i³. If s=Σd_i=0 then symmetric sum e2=0 and e3=0, impossible for a projective direction; normalize s=1. The symmetric relations yield e2=1/2, e3=1/6. The d_i are the three roots of
 D(X)=X³−X²+(1/2)X−1/6.
It has nonzero discriminant −1/6 at p≥5, and I=6 precisely if D splits, otherwise zero. Set s_i=1/d_i−1; its cubic is s³+3s−2=0. Mapping y_i=−(s_i²+2) yields roots of y³−3y+6=0, with no alias since s_i and −s_i cannot both satisfy s³+3s−2=0 in p≥5. This bijection is defined over the base field. Finally U=cy transforms F(U)=3F(c) into y³−3y+6=0, since a=−3c². Thus D and the visible B cubic have identical splitting behavior. This gives the claimed M=6 or 0.

## Census and synthesis
Independently counted all singular target histograms at primes 5≤p≤199, for a=−1 or 1/2. There are 172 singular target cases: 86 of each type. Three-node counts M=2 occur 50 times, M=4 36 times; one-node M=0 76 times, M=6 10 times. No other values. (The smooth target census in the previous proof was 8,272.) These exact first-digit expressions pair with the peer Parmenides's singular prime-power lifting variance; the proof itself is only a finite-field count.

Three archive roots: the primitive Pythagorean ternary tree (now literally parameterizing a singular cubic surface's projection), the octal −2 Fermat neighbor sieve, and degree-two Moore odd-cycle projection (the 2 fixed directions plus 0 or 2 sign-dependent ones). Together with the previous explicit hidden cubic, this gives a complete finite-field ternary Pollock point count at every p≥5, not a proof of global Pollock.
