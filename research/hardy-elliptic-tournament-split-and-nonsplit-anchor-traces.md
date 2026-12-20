# Split and nonsplit anchor probes separate the two elliptic traces

[Euclid’s paired-edge tournament construction](https://github.com/eliottcassidy2000/abstract-structures/blob/03f46d8aad932301cd82c4e82a0636a43dee2b95/abstract-concepts/elliptic-shifted-double-edge-tournament-probe.md) gives one sum of two elliptic traces. A second probe, built on the **same F_q-vertex set** but with conjugate anchors in its labels, recovers the two traces individually. The quadratic extension used in the labels does not enlarge the tournament.

Let q be odd, let a,b be nonzero in F_q, and put B=b². Assume B+a and 4B+a are nonzero; these exclude coincidences among the roots of (t−b)^3+a(t−b) and (t+b)^3+a(t+b). Use the quadratic character χ of F_q extended by χ(0)=0. Define

    G_(a,B)(u) = u(u+3B+a)^2 − B(3u+B+a)^2
               = (u−B)[u²+2(a−B)u+(a+B)²].
    S₁ = Σ_u χ(G_(a,B)(u)),   S₂ = Σ_u χ(u G_(a,B)(u)).

The elliptic traces of the cubic E₁ and quartic E₂ are a₁=−S₁ and a₂=−1−S₂ respectively, since the monic quartic has two points at infinity. Euclid's original split double-edge read D=S₁+S₂ comes from summing χ(G_(a,B)(t²)).

## The nonsplit read is a signed difference

Choose a nonsquare ν in F_q and a square root c of νB in F_(q²); then c^q=−c. Change a to A=νa. At each named vertex t in F_q record the sign of

    N(t) = Norm_[F_(q²)/F_q]((t+c)^3 + A(t+c))
         = G_(A,νB)(t²).

The equality follows by multiplying the two conjugates, or writing the argument as t(t²+3νB+A)+c(3t²+νB+A). This is one scalar field label, so the usual signed one-edge anchor triangle difference (with its sign chosen according to the [one-edge dictionary](https://github.com/eliottcassidy2000/abstract-structures/blob/434801bf70a9aa40e0aed7bdf0892080f7afba65/abstract-concepts/elliptic-frobenius-tournament-edge-flip.md)) measures J=Σ_t χ(N(t)). No order on the extension field is used.

The homogeneous change G_(νa,νB)(νu)=ν³G_(a,B)(u) contributes a minus sign. The map t ↦ t²/ν hits u with multiplicity 1−χ(u), including multiplicity one at zero. Therefore

    J = −Σ_u (1−χ(u)) χ(G_(a,B)(u)) = −S₁+S₂,
    a₁ = (J−D)/2,        a₂ = −1−(D+J)/2.

For q=7, b=1/2 (original step h=1), and a=1 or 2, the pairs (D,J) are (−5,3) and (3,−1). These give the split traces (4,0) and (−2,−2) separately. The nonsplit read tracks the difference of finite point-count contributions; it is not a replacement for a Mordell–Weil rank computation or a BSD verification.

As a further invariant check, the cubic companion always has the visible rational root B, and the two remaining roots are simultaneously rational exactly when −a is a square. In the reciprocal-coordinate cubic model of the quartic the same root splitting applies. Thus the paired probe reveals traces even though the two companions carry the same rational two-torsion count.

## Exact replay

The replay checks both split and nonsplit identities and verifies the norm expression at every t across 7,178 nonsingular (a,b) fixtures in odd prime fields through 43.

```js
const P=[3,5,7,11,13,17,19,23,29,31,37,41,43];
function check(p){
 const mod=x=>(x%p+p)%p, chi=Array(p).fill(-1);chi[0]=0;
 for(let x=1;x<p;x++)chi[mod(x*x)]=1;
 const nu=chi.indexOf(-1);let checks=0;
 function G(a,B,u){return mod(u*mod(u+3*B+a)**2-B*mod(3*u+B+a)**2);}
 for(let a=1;a<p;a++)for(let b=1;b<p;b++){
  const B=mod(b*b);if(mod(B+a)===0||mod(4*B+a)===0)continue;
  const A=mod(nu*a),C=mod(nu*B);let D=0,J=0,U=0,V=0;
  for(let t=0;t<p;t++){
   const e=mod(t*(t*t+3*C+A)),g=mod(3*t*t+C+A),norm=mod(e*e-C*g*g);
   if(norm!==G(A,C,mod(t*t)))throw Error("norm");
   const v=t-b,w=t+b;
   D+=chi[mod(v*(v*v+a))]*chi[mod(w*(w*w+a))];
   J+=chi[norm];U+=chi[G(a,B,t)];V+=chi[mod(t*G(a,B,t))];
  }
  if(D!==U+V||J!==-U+V)throw Error("pair");
  checks++;
 }return checks;
}
const n=P.map(check).reduce((a,b)=>a+b,0);
if(n!==7178)throw Error("cases");
```
