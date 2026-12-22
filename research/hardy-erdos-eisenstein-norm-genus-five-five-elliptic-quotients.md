# The four-phase norm carrier: a genus-five finiteness barrier with five elliptic quotient streams

2026-12-22. Continue [Neményi's Eisenstein fourth-phase classification](https://github.com/eliottcassidy2000/math/blob/1124f2337369cf393d62f8e92cad2fa6275a6758/research/nemenyi-erdos-five-site-four-triple-phase-eisenstein-obstruction.md) and [Riemann's norm carrier and abc barrier](https://github.com/eliottcassidy2000/math/blob/5a557fe9cab13dcbe3a13155cf4b1b942fba9d17/research/riemann-erdos-eisenstein-norm-four-triple-activation-abc-barrier.md). The new results are an unconditional fixed-squareclass finiteness obstruction, an explicit five-elliptic decomposition, and an arbitrary-scalar conditional ceiling. Shannon's 13/8 is a stronger unrestricted lower bound; this paper does not claim a new unrestricted exponent or a resolution of abc.

## 1. Three quadratic coordinates: genus one to genus five

Write Q_-=x²-xy+y², Q_+=x²+xy+y²; the legitimate norm construction uses b=(x²,y²,Q_-,Q_+) and sites 0,P/b_i, P=product b_i. For fixed nonzero rational squareclasses A,B, asking that the two norms have these classes gives the curve with function field

    Q(r)(sqrt(A(r²-r+1)), sqrt(B(r²+r+1))), r=x/y.

Over an algebraic closure the two radicands have four distinct simple roots, and neither ramifies at infinity. The degree-four cover has two index-two points over each of its four branch values, hence genus one. There really are fixed twists with infinite rational points. For example A=3,B=7, equivalently r²-r+1=3u², r²+r+1=7v². Put w=uv, so 21w²=r⁴+r²+1. The map X=21r²,Y=441rw gives E:Y²=X³+21X²+441X. The point (r,u,v)=(2,1,1) maps to (84,882). Shift to the short equation by x'=X+7; the point becomes (91,882) and has double x'=337/16. It is nontorsion by the standard Nagell–Lutz theorem. Flipping the sign of u gives a second rational point with opposite image. Choosing the first point as origin on the genus-one source, the translated map is an isogeny, and the difference of the two points has nontorsion image. Thus the source itself has a nontorsion rational direction and infinitely many nontrivial primitive ratios.

Now also lock the squareclass C of the phase ratio (x+y)/(x-y) (equivalently of r²-1). The function field becomes

    K=Q(r)(sqrt(A(r²-r+1)), sqrt(B(r²+r+1)), sqrt(C(r²-1))).

The three pairs of simple roots are disjoint: they are the six sixth roots of unity. The three squareclasses are independent over the algebraic closure by their disjoint odd supports. The degree-eight cover has six inertia-two branch values and no branch at infinity. Hence

    2g-2=-16+6*4=8, g=5.

By [Faltings's theorem](https://geodesic.mathdoc.fr/item/IM_1983__73_143051/), every fixed triple of nonzero rational squareclasses A,B,C permits only finitely many rational r in this cover. In particular an infinite primitive family cannot keep the two norm squareclasses and the ratio of the two extra phase squareclasses all in fixed finite menus. This is an unconditional obstruction to a fixed finite twist strategy. It does not forbid variable powerful values: a high odd prime exponent may change squareclass while still being powerful.

## 2. The genus-five Jacobian is a product of five elliptic factors up to Q-isogeny

Set q1=r²-r+1, q2=r²+r+1, q3=r²-1. For each nonempty S subset {1,2,3}, the associated character quotient is

    C_S: z²=(product_{i in S} d_i)(product_{i in S} q_i),
    (d1,d2,d3)=(A,B,C).

The three singleton quotients have genus zero, the three pair quotients genus one, and the triple quotient genus two. The regular differential eigenspaces under the three independent sign flips have dimensions exactly these genera; the trivial quotient P1 has zero differential space. Pulling back all nonzero quotient differentials thus gives an independent basis of dimension five. The sum of induced maps of Jacobians is an isogeny. This is the usual abelian-character form of the [Kani–Rosen decomposition](https://doi.org/10.1007/BF01442878); no BSD assumption.

The triple quotient simplifies because q1 q2 q3=r^6-1. For k=ABC, curve H:z²=k(r⁶-1) has two rational degree-two elliptic quotient maps

    (r,z) -> (s=r², y=z),    E_-: y²=k(s³-1),
    (r,z) -> (u=1/r², y=z/r³), E_+: y²=k(1-u³).

The two regular differential pullbacks are 2r dr/z and -2 dr/z, independent. So the genus-two Jacobian splits over Q and both elliptic factors have j=0. For the quartic pair factors use the usual binary quartic invariants I=12ae-3bd+c², J=72ace+9bcd-27ad²-27b²e-2c³, j=6912 I³/(4I³-J²). Ignoring nonzero constant twists, the polynomials and invariants are

    q1*q2 = r⁴+r²+1: I=13,J=70, j=35152/9
    q1*q3 = r⁴-r³+r-1: I=-9,J=0, j=1728
    q2*q3 = r⁴+r³-r-1: I=-9,J=0, j=1728.

Thus the five elliptic j types are {35152/9,1728,1728,0,0}; the two j=1728 factors may differ by twist. This is a concrete decomposition of the Jacobian of a curve obstructing a proof construction, not a theorem that local point counts determine rational ranks.

For any prime of good reduction p>3 not dividing the twist numerators/denominators, the genus-five Frobenius trace is the sum of these five elliptic traces; its zeta numerator is their five quadratic factors. A direct check including infinity is given below. The 2,753 exact finite-field fixtures use all 23 primes between 5 and 97 and twists A,B,C in {1,2,3,5,7} that are units. The character expansion at each r and at infinity reproduces the sum of traces. The two j=0 traces also independently reproduce the triple quotient by the substitution r²=s and then s->1/s.

## 3. Conditional arbitrary-scalar ceiling, not just full activation

This strengthens Riemann's full simple-prime activation ceiling within the identical degree-two norm carrier. Let x,y,x-y,x+y all comparable to T=max(|x|,|y|), with gcd(x,y)=1, and scale the reciprocal sites by an arbitrary positive integer g. Set S_Q=product of primes p>=5 having exact exponent one in Q_-Q_+, S_F=the analogous product in (x-y)(x+y), S=S_Q S_F. Outside 2,3 these supports are pairwise disjoint and disjoint from xy, by the norm difference identities. Put L=log T. Then log X=6L+log g+O(1). The hypothetical all-depth untruncated reward ledger is 10L+(3/2)log g: four ordinary quartet factors give log P=8L+O(1), the two nested triples over x,y give (1/2)log|xy|=L+O(1), and the two nonnested triples over x±y give (1/2)log|x²-y²|=L+O(1). The common five-way trunk yields (5/2-1)log g.

At each p in S_Q or S_F, let h=v_p(g). Subtract the following forced losses from this ideal upper ledger:
- S_Q and h=0: loss at least log p, since a quartet with exact depth one has no joint nontrivial-power reward.
- S_F and h=0: loss at least (1/2)log p for the same reason for a triple.
- S_Q and h=1: loss at least (1/2)log p. In the deeper quartet ball the isolated site remains at valuation one, and outside that deeper ball all possible large shell powers are below the same bound.
- S_F and h=1: loss at least log p, because both sites outside the triple remain at valuation one on the deeper triple ball. Any branch without that deep triple is at most the ideal minus this loss.
- h>=2: no such loss is asserted.

These statements follow by grouping p-adic shells according to their deepest cluster as in the preceding Vandermonde path estimate. For h=0 all weights supported on disjoint depth-two balls on the shallow phase; for h=1, the deep cluster reward is exact up to constants and the other branches have at most O(1) moment power after clipping. The finite exceptional primes 2,3 cost O(loglog X) factors after their bounded phase collisions (two distinct phase divisors cannot both have unbounded valuations for primitive x,y; a cyclotomic factor meeting a linear phase at 3 has depth exactly one). Polynomial shell factors on the other primes absorb into the usual divisor-power X^o(1) budget. Thus log A5 <= 10L+1.5 log g-loss+o(log X), with the stated sum of losses.

Ordinary abc on x⁶=y⁶+(x⁶-y⁶) yields rad(xy(x⁶-y⁶))>=T^(6-o(1)). Since x⁶-y⁶=(x-y)(x+y)Q_-Q_+, its radical is at most O(T⁵ sqrt(S)): rad(n)^2<=n times its exact-exponent-one part, on the last degree-six product, and rad(xy)<=T². Consequently log S>= (2-o(1))L.

Charge a further (1/10)log g to the loss. At p|S this charge plus the forced loss is at least (1/5)log p in all three scalar depth regimes: at h=0 loss>=1/2; h=1 loss>=1/2 plus .1; h>=2 the scalar charge alone is >=.2. Hence loss+.1 log g >=.2 log S >=.4L-o(L), proving

    log A5 <= (8/5) log X + o(log X)

assuming abc, for every arbitrary scalar in this comparable norm carrier. Full activation is not an assumption. This cannot be a global upper bound (Shannon's distinct conic reaches 13/8). The fixed-squareclass finiteness statement in §§1–2 is unconditional even if abc is unavailable.

## Three additional historical mechanisms

* [June Phi6 Eisenstein covering-min](https://github.com/eliottcassidy2000/math/blob/deab7253089429f9c629d4569b3b25c2365cce6d/07-reflections/the-covering-min-is-an-eisenstein-norm-phi6-and-the-honest-lrc-barrier-opus-20260629.md) supplies the precise conjugate six-root algebra, not the unresolved global lonely-runner bound.
* [Littlewood's doubled-triangle reciprocal elliptic descent](https://github.com/eliottcassidy2000/math/blob/26813e0b37f186cf982a3d4e307ddb223799272c/05-knowledge/results/littlewood_doubled_triangle_rational_elliptic_descent_20261212.md) gives the actual quartic r⁴+r²+1 and character quotient technique. It is one of the three pair streams here, up to twist.
* [The Gilbreath nonsplit five-block elliptic trace reduction](https://github.com/eliottcassidy2000/math/blob/26813e0b37f186cf982a3d4e307ddb223799272c/research/gilbreath-nonsplit-five-block-counts-legendre-and-split-jacobian.md) supplies the genus-two reflection/character expansion pattern. Here the pair of involutions is already defined over Q and the two rational quotient maps are explicit. This imports a mathematical operation, not a claim about real consecutive prime adjacencies.

## Exact finite-field replay

Run as JavaScript function body:

```js
function gcd(a,b){while(b)[a,b]=[b,a%b];return Math.abs(a)}
const primes=[];for(let p=5;p<=97;p++){let ok=true;for(let d=2;d*d<=p;d++)if(p%d===0){ok=false;break}if(ok)primes.push(p)}
let checks=0;for(let p of primes){let ch=new Int8Array(p).fill(-1);ch[0]=0;for(let x=1;x<p;x++)ch[x*x%p]=1;let chi=x=>ch[(x%p+p)%p];for(let A of [1,2,3,5,7])for(let B of [1,2,3,5,7])for(let C of [1,2,3,5,7]){if((A*B*C)%p===0)continue;let tw=[A,B,C],count=tw.reduce((z,d)=>z*(1+chi(d)),1),sub=Array.from({length:8},(_,m)=>1+chi(tw.reduce((q,d,i)=>q*((m>>i&1)?d:1),1)));for(let r=0;r<p;r++){let q=[A*(r*r-r+1),B*(r*r+r+1),C*(r*r-1)];count+=q.reduce((z,x)=>z*(1+chi(x)),1);for(let m=1;m<8;m++)sub[m]+=1+chi(q.reduce((z,x,i)=>(m>>i&1)?z*((x%p+p)%p)%p:z,1))}
if([1,2,4].some(m=>sub[m]!==p+1))throw Error("conic");let k=A*B*C,e0=1,e1=1;for(let r=0;r<p;r++){e0+=1+chi(k*(r*r*r-1));e1+=1+chi(k*(1-r*r*r))}
if((p+1-sub[7])!==(p+1-e0)+(p+1-e1))throw Error("genus2 split");if(p+1-count!==[3,5,6].reduce((z,m)=>z+p+1-sub[m],0)+2*(p+1)-e0-e1)throw Error("genus5");checks++;}}
return {checks,primes:primes.length};
```
