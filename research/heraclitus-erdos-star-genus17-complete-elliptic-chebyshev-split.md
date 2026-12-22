# Every rational pure-triple star's genus-17 cover splits completely via a cubic Chebyshev map

2026-12-22. Extends [our rational star classification](https://github.com/eliottcassidy2000/math/blob/ea53a43b3f02c781abf1a75acd279366fb0036dc/research/heraclitus-erdos-quadratic-pure-triple-star-realization-and-abc-ceiling.md), Gauss's fixed-squareclass genus-17 cover, and Parmenides's fifteen-elliptic-plus-genus-two ledger and special midpoint split. The remaining genus-two factor splits **for every nondegenerate rational star spacing, including nonmidpoint cases**, by a degree-three elliptic map rather than a special degree-two symmetry. This does not annul Faltings finiteness or prove a moment exponent.

## The missing genus-two curve is a Chebyshev curve

Center the three rational pencil spacings a,b,c by a+b+c=0. The star conic is
    z²+3u²=(a²+b²+c²)/2=3r,
    r=(a²+b²+c²)/6 >0.
The four named phase values of u are infinity and u1=a/2,u2=b/2,u3=c/2 (the three opposite-sign outer triple fibers), and the degree-two projection from the conic to u has branch values ±sqrt(r). These are distinct from each other and the marked fibers as long as the spacings are distinct: z² at an outer phase is the square of half the other two spacings' difference.

Over K=Q(sqrt(r)), choose the deck coordinate t=z/(u+sqrt(r)). Then t→−t is the involution and
    t²=-3(u-sqrt(r))/(u+sqrt(r)).
It is a genuine rational parameter over K, since u,z are recovered from t. Each of the four quadratic phase factors, after this linear fractional coordinate change, is a constant times t²−d_i up to a squared denominator; d_i are distinct nonzero elements of K. Fixed squareclasses merely change the four constants.

For clarity, use the full multiquadratic cover formed by adjoining square roots of all four phase factors. Its degree16 and eight simple branch points give genus17. For any subset I of phases the character quotient is y²=D_I prod_(i in I)(t²−d_i), with fixed twists D_I∈K*. The two involution quotients use x=t² and either y or ty, so their branch polynomials are prod(x−d_i) and x prod(x−d_i), respectively. Pullback regular differentials split the two hyperelliptic-sign eigenspaces; the character projectors likewise split the full Jacobian up to isogeny. The six pairs give six elliptic factors; the four triples give eight; the full character gives one elliptic and one genus-two factor. This is the previous 15+2 accounting.

The genus-two factor's six branch locations in x=t² are 0,infinity,d1,d2,d3,d4. Undo the displayed Möbius change to u: they are precisely ±sqrt(r), infinity, u1,u2,u3. Because squareclasses differing by an even divisor on P1_K differ by a square times a constant, this factor is a quadratic twist over K of

    C: y² = D (u²-r) (4u³-3ru-q),
    q=4 u1 u2 u3 = abc/2,  D∈K*.

Indeed sum u_i=0 and sum u_i²=3r/2, hence sum pair u_i u_j=−3r/4. Notice the special cubic is not accidental: after scaling u by sqrt(r) it is T3(u)−q/r^(3/2).

## The degree-three elliptic cover

Set U=4u³-3ru. The elementary scaled Chebyshev identity is
    U²-r³ = (u²-r)(4u²-r)².

Therefore the two rational functions
    U=4u³-3ru,
    V=(4u²-r)y
satisfy the exact elliptic equation
    E: V² = D (U²-r³)(U-q).
The three elliptic branch values are distinct, since q²≠r³ by the separation of the three real outer phases (also by the cubic discriminant). The rational map C→E extends to smooth projective curves and has degree three: the composition with the U-coordinate double cover has degree six (u-degree three times the hyperelliptic degree two). In particular its pullback on Jacobians is a nonzero elliptic subvariety. Poincare reducibility supplies the complementary elliptic subvariety over K (the connected kernel of the norm map); the sum map is an isogeny. This works for arbitrary twist D and arbitrary rational distinct a,b,c with sum zero. The explicit quotient has
    j(E)=64(q²+3r³)^3/[r³(q²-r³)^2],
from the three branch points, independent of the twist. At a midpoint q=0 and j=1728. No split isogeny of degree one, rank equality from a local count, or integral splitting is asserted.

**Conclusion:** every such genus-17 fixed-squareclass cover has a Jacobian isogenous over K to a product of **17 elliptic curves**, not 15 elliptic curves and an unsplit genus-two abelian surface. The previously known midpoint-specific involution split is compatible with but not necessary for this global statement. This reduction gives a concrete way to decompose arithmetic trace/rank questions into elliptic factors. It does NOT make fixed-squareclass points infinite; the cover is still genus17 and Faltings still applies. Neither abc nor a variable-prime saturation result follows.

## Exact arithmetic replay

Five distinct triples of outer roots (including nonmidpoint shapes), three twists and small good primes. Independently evaluated C over F_p and F_(p²), E over F_p, checked the exact map identity for 121,332 field inputs, and checked that the residual genus-two Frobenius polynomial is a valid degree-two elliptic Weil polynomial in all 156 good panels. Specifically with elliptic traces te,tf, the genus-two coefficient a2 must be 2p+te*tf; the residual trace bound tf²<=4p was also verified. These finite checks supplement the algebraic proof, not replace it.

## Three archival mechanisms

- [March S116m Lucas-Lehmer / Chebyshev norm chain](https://github.com/eliottcassidy2000/math/blob/edfcad56b62b57691d62e931eae8f612866be5cd/05-knowledge/results/chain_product_s116m.out): the polynomial power map is an exact norm identity rather than a numerical sequence match. Here its degree-three Chebyshev counterpart turns the missing genus-two factor into an elliptic cubic.
- [Cubic CM theta block for the Artin port](https://github.com/eliottcassidy2000/math/blob/8946f0c0fff0f8b371a2a58b08524350bca1f566/05-knowledge/results/grh_overnight_balance_20261209/ELLIPTIC-THETA-BLOCK.md): a literal degree-three geometric carrier is more informative than a formal three-label quotient. Here the map to E is an actual morphism whose pullback gives an elliptic factor; it is a cover from genus two, not that CM self-isogeny or an Artin theorem.
- [Paley matching rotation genus-two correction](https://github.com/eliottcassidy2000/math/blob/bc72ea63aad2cb32611b01d570e73e38b8a4dd4f/05-knowledge/results/nemenyi_paley_disjoint_flip_cycle_index_genus_two_correction_20261212.md): separate rational eigenspace splitting over the correct field from the descent of its Frobenius trace. Here the character/deck splitting is over K and the Chebyshev map is exact there; the Fp and Fp² panels read the actual complement. No Paley counting formula is imported.

```js
const mod=(x,p)=>(x%p+p)%p;function f2(p){let sq=new Set(Array.from({length:p},(_,i)=>i*i%p)),d=2;while(sq.has(d))d++;return {add:(a,b)=>[mod(a[0]+b[0],p),mod(a[1]+b[1],p)],mul:(a,b)=>[mod(a[0]*b[0]+d*a[1]*b[1],p),mod(a[0]*b[1]+a[1]*b[0],p)]}}let checks=0,maps=0,rows=[];for(let roots of [[0,3,-3],[3,6,-9],[3,12,-15],[-9,-3,12],[6,9,-15]]){let r=2*roots.reduce((s,x)=>s+x*x,0)/3,q=4*roots.reduce((s,x)=>s*x,1);for(let twist of [1,2,-1])for(let p of [5,7,11,13,17,19,23,29,31,37,41,43]){if(mod(twist*r*(r*r*r-q*q),p)===0)continue;let {add,mul}=f2(p),num=x=>[mod(x,p),0],neg=a=>[mod(-a[0],p),mod(-a[1],p)],sub=(a,b)=>add(a,neg(b)),k=a=>a[0]+p*a[1],S=new Set(),S1=new Set();for(let i=0;i<p;i++)for(let j=0;j<p;j++)S.add(k(mul([i,j],[i,j])));for(let i=0;i<p;i++)S1.add(i*i%p);let C1=1,C2=1,E1=1;for(let i=0;i<p;i++)for(let j=0;j<p;j++){let x=[i,j],xx=mul(x,x),U=mul(x,sub(mul(num(4),xx),num(3*r))),c=mul(num(twist),mul(sub(xx,num(r)),sub(U,num(q)))),e=mul(num(twist),mul(sub(mul(U,U),num(r**3)),sub(U,num(q)))),g=sub(mul(num(4),xx),num(r));if(k(mul(c,mul(g,g)))!==k(e))throw Error("map");maps++;let z=k(c);C2+=z===0?1:S.has(z)?2:0;if(j===0)C1+=z===0?1:S1.has(z)?2:0;}for(let u=0;u<p;u++){let z=mod(twist*(u*u-r**3)*(u-q),p);E1+=z===0?1:S1.has(z)?2:0}let t1=p+1-C1,t2=p*p+1-C2,te=p+1-E1,tf=t1-te;if((t1*t1-t2)/2!==te*tf+2*p||tf*tf>4*p)throw Error("elliptic complement");checks++;if(rows.length<4)rows.push({roots,r,q,twist,p,C1,C2,E1,te,tf})}}return {checks,maps,rows}
```
