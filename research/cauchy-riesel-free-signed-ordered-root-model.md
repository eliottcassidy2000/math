# A rational ordered-root model with a free signed six-clock

[Neményi's rational model](https://github.com/eliottcassidy2000/math/blob/e0c2fe1bcbf6a6c7d75a2773ea57451c1e87ee23/research/nemenyi-riesel-rational-model-four-elliptic-factors.md) has four elliptic factors but its extra holomorphic involution fixes points at infinity. [Fermat's signed chart](https://github.com/eliottcassidy2000/math/blob/c22f50b3375c6661a0c57cb49b93f7ec59fd458c/research/fermat-riesel-signed-clock-real-elliptic-oval.md) calls instead for a fixed-point-free antiholomorphic involution. A sign-definite cubic pencil realizes both the rational splitting and this signed cover type.

Over the homogeneous base [x:z] take the three ordered roots in the line bundle O(1) of
```
 t³+3(x²+z²)t+2x³=0.
```
The discriminant is −108[(x²+z²)³+x⁶]. Its six zeros are simple: at z=1, a multiple zero would give q=x²/(x²+1) with q²=q³=−1, impossible; neither x=0 nor z=0 is a zero. The one-root plane cubic E is smooth: a singular finite-sheet point would have both the base and the fiber derivative vanish, inconsistent with simple discriminant branching. There is no additional point with x=z=0. Therefore it is irreducible and the splitting cover X has group S₃ (the discriminant is nonsquare). Its inertia groups are transpositions. The discriminant curve B has genus two, and X→B is a free cyclic triple cover, so X has genus four.

Over every real base point, including infinity, t↦t³+3(x²+z²)t+2x³ is strictly increasing and has exactly one real root. Thus complex conjugation c acts on the three roots as a transposition at every real fiber. It fixes no point of the ordered-root curve and commutes with the deck 3-cycle σ because relabeling is defined over Q. The product cσ generates a free C₆ action: its cube is c, its nonidentity even powers are deck rotations, and the other odd powers square to nonidentity deck rotations. The quotient is nonorientable, with χ=−6/6=−1, hence genus three; its orientation double cover is B. This proves the signed covering geometry, not a realization of the exact marked 24-crossing graph embedding.

The one-root E has j=−216. On the chart t≠0, set X=−6x/t−3, Y=18z/t to get Y²=X³−27X−162; the remaining point [x:z:t]=[0:1:0] is the rational flex. The discriminant curve B has equation w²=−3[(x²+1)³+x⁶]. Its two involutions over x↦−x give elliptic factors
```
 E_+: W²=−3[(u+1)³+u³],
 E_−: V²=−3[(U+1)³+1].
```
The second substitution uses U=1/x², V=w/x³. Their pullbacks occupy opposite eigenspaces for the first involution because the two involutions differ by the hyperelliptic one. The reflection pullbacks for the free triple similarly give E² on the Prym, hence J(X) is isogenous over Q to E²×E_+×E_−. At p=5 the traces of the three classes are respectively 1,4,0, so they really are distinct over Q. The elliptic factor E has one real oval, as witnessed already by the real cubic pencil.

Exact replay at p=5,7,11,13,17,19,23,29,31 (these all have good reduction; the same simple-discriminant check works away from 2,3):
```js
function led(p){
 const mod=a=>(a%p+p)%p, S=Array(p).fill(0);for(let a=0;a<p;a++)S[mod(a*a)]++;
 let U=1,V=1,E=0,B=0,X=0;
 const f=u=>-3*((u+1)**3+u**3);
 for(let x=0;x<=p;x++){
  const inf=x===p,a=inf?3:3*(x*x+1),b=inf?2:2*x**3;
  let n=0;for(let t=0;t<p;t++)n+=+(mod(t**3+a*t+b)===0);
  const m=S[mod(inf?-6:f(x*x))];
  E+=n;B+=m;X+=m===1?3:n===3?6:0;
  if(!inf){U+=S[mod(f(x))];V+=S[mod(-3*((x+1)**3+1))];}
 }
 if(B!==U+V-(p+1)||X!==2*E+U+V-3*(p+1))throw Error(p);
 return [E,U,V,B,X].map(n=>p+1-n);
}
for (const p of [5,7,11,13,17,19,23,29,31]) console.log(p,led(p));
```
Here an unramified ordered fiber contributes six points iff all roots are rational. At a discriminant zero, the two distinct roots are rational (one is the unique repeated root), so the three points of the normalized ordered fiber are rational. The branch corrections are included in the replay. No arithmetic Riesel assertion follows.
