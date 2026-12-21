# Two explicit refinements of the marked genus-four clock: a free signed rational model and zeta twins

[The ordered-root genus-four model](https://github.com/eliottcassidy2000/math/blob/cb35bcbc24184c56c1bf83d85ec5510d022a3b16/research/erdos-riesel-dihedral-prym-rational-model-paley-blindness.md) realizes the orientation-preserving cover, and [Fermat's signed real-oval condition](https://github.com/eliottcassidy2000/math/blob/c22f50b3375c6661a0c57cb49b93f7ec59fd458c/research/fermat-riesel-signed-clock-real-elliptic-oval.md) asks for a genuinely free real involution. The following variant realizes both free actions at once.

## A rational model with a free signed C6 action

Take the ordered roots of

    t³+(x²+z²)t+x³=0.

The one-root curve E is a smooth plane cubic. Its partials are 3t²+x²+z², x(2t+3x), 2zt. In characteristic zero they cannot vanish simultaneously at a projective point: if z≠0 then t=0 and x=0 would leave the first partial nonzero; if z=0 then x≠0 and t=−3x/2 leaves first partial 31x²/4. Its discriminant binary sextic is

    −4(x²+z²)³−27x⁶.

It has six simple complex zeros: set z=1,y=x²; both y and y+1 are nonzero at a root and a repeated root would require ((y+1)/y)³=((y+1)/y)²=−27/4, impossible. There is no root at infinity. The connected S3 splitting curve is the smooth complete intersection

    u²+uv+v²=−(x²+z²),
    uv(u+v)=x³.

Indeed the one-root cover is connected and the simple inertia transpositions force S3. The six simple branches give genus four. The order-three rotation σ of ordered roots is free. Complex conjugation c is also free: the displayed quadric is positive definite over the reals when brought to one side, so X(R) is empty. It commutes with σ, and t=cσ² is a free orientation-reversing generator of order six, with t²=σ. Freeness of odd non-involutory powers follows by cubing; even powers are deck rotations. Thus this realizes the *full signed free C6 action* on a genus-four curve, over a rational algebraic model. Its quotient by C6 is a nonorientable genus-three surface by Euler characteristic. This establishes the action type, not a metric identification with the specific Mondrian drawing.

At (x,t,z)=(0,0,1) the one-root cubic has a flex with tangent t=0. Making that line infinity, and replacing x by −x, gives the Weierstrass equation

    E: Y²=X³−X²−1.

Its discriminant is −496=−16·31, c4=16, j=−256/31. This is an exact rational instance of one real oval, and the discriminant curve B has equation w²=−4(x²+z²)³−27x⁶ in the weighted projective plane. It also has no real points. Our [A2 polarization and three-class Frobenius rule](https://github.com/eliottcassidy2000/math/blob/373a3207fb487cd66991b3336b39089bd7fe711c/research/shannon-riesel-prym-a2-polarization-and-frobenius-three-classes.md) applies with rational reflection and deck marks; the geometric C6 generator uses real conjugation rather than a holomorphic arithmetic rotation.

## Explicit zeta twins in the previous model

For the earlier t³−3tz²−2(x³+xz²) model, all deck permutations are rational. Twist the curve by a constant deck permutation g∈S3 over F_p. A finite field's procyclic Galois group admits the cocycle sending Frobenius to g, so each twisted curve exists. In the transposition twist, choose nonsquare d and set s=u+v, w=(u−v)/sqrt(d); the equations over F_p become

    3s²+dw²=12z²,
    dsw²−s³=8(x³+xz²).

The base genus-two curve is quadratically twisted precisely for transpositions. The elliptic source E_0 of the reflection descent is unchanged.

For each rational unramified x, a twisted ordered-root fiber gives |C_S3(g)| points if its old Frobenius splitting type is conjugate to g⁻¹, otherwise zero. In a rational simple branch fiber, the three points are all rational in the original model (the double root and singleton root are rational), and the twist retains exactly the fixed points of g on the three slots. If I,T,C,B count split, transposition, cyclic and branch fibers on P1(F_p), the three total point counts are therefore

    X_id=6I+3B, X_trans=2T+B, X_cycle=3C.

At p=11 these are 12,16,6, with traces 0,−4,6. Both the original and transposition-twisted curves at p=23 have 24 points, but considerably more is true. The elliptic and base traces both vanish at p=23 (E and B each have 24 points). The quadratic twist of a genus-two Frobenius polynomial with trace zero has the same polynomial, since the cubic and linear coefficients both vanish by the functional symmetry. Likewise the identity and transposition Prym polynomials coincide at a=0. Thus **all extension-field point counts agree** for the two marked genus-four curves, even though their reflection-clock permutation classes are different. They are not isomorphic as marked ordered-root covers with the permitted deck relabeling, since the identity and transposition are not conjugate. No assertion here about unmarked geometric automorphisms of the models.

A direct F_(23²) count gives E=576, B=550, hence the B polynomial T⁴+10T²+529. The shared genus-four polynomial is

    T⁸+56T⁶+1518T⁴+29624T²+279841.

The cyclic twist also has 24 points at p=23, but a different quartic Prym polynomial, T⁴−23T²+529, distinguishable over the square extension. So one trace loses the whole three-class mark here, and all zeta data still lose two of the classes.

## Replay

```js
function count(p){
 let c=[0,0,0,0],m=x=>((x%p)+p)%p;
 for(let x=0;x<=p;x++){
  let inf=x===p,b=m(x*x*x+x),d=m(inf?-3:3*(1-b*b)),r=0;
  for(let t=0;t<p;t++)r+=+(m(inf?t*t*t-2:t*t*t-3*t-2*b)===0);
  if(d===0)c[3]++;else if(r===3)c[0]++;else if(r===1)c[1]++;else c[2]++;
 }
 let [i,t,g,b]=c, E=3*i+t+2*b,B=2*(i+g)+b;
 return {p,E,B,X:[6*i+3*b,2*t+b,3*g]};
}
for(let p of [5,7,11,13,17,19,23,29,37,41,43,47]){
 let z=count(p),a=p+1-z.E,b=p+1-z.B;
 if(z.X.map(n=>p+1-n).join()!==[b+2*a,-b,b-a].join())throw Error(p);
}
console.log(count(11),count(23));
const p=23,P=p*p,mod=n=>(n%p+p)%p;
const add=(x,y)=>mod(x%p+y%p)+p*mod((x/p|0)+(y/p|0));
const neg=x=>mod(-(x%p))+p*mod(-(x/p|0));
const mul=(x,y)=>{let a=x%p,b=x/p|0,c=y%p,d=y/p|0;return mod(a*c+5*b*d)+p*mod(a*d+b*c)};
const sq=Array(P).fill(0),ttab=Array(P).fill(0);
for(let x=0;x<P;x++)sq[mul(x,x)]++;
let E=0,B=sq[neg(3)];
for(let t=0;t<P;t++){let tt=mul(mul(t,t),t);ttab[add(tt,neg(mul(3,t)))]++;if(tt===2)E++}
for(let x=0;x<P;x++){let b=add(mul(mul(x,x),x),x);E+=ttab[mul(2,b)];B+=sq[mul(3,add(1,neg(mul(b,b))))]}
if(E!==576||B!==550)throw Error("square");
```

The signed cover is a literal real geometry repair rather than an arithmetic Riesel solution. The zeta twins reinforce the distinction between an invariant of the entire geometry and a marked transport: see the archived [hexad parity lifts](../05-knowledge/results/aliquot_signed_hexad_parity_lifts_20261209/README.md), [K4/toothpick read](k4-toothpick-chan-pak-and-signed-partner-read.md), and [cyclotomic elliptic bridge](../04-computation/experiments/hn_elliptic_bridge_20261016c.py).
