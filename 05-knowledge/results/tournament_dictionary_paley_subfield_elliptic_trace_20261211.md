# A marked Paley line realizes elliptic Frobenius traces exactly

**PROVED.** Let p≥7 be prime with p≡3 mod 4, and make the ordinary Paley tournament on F_(p³), using skew entries A_(x,t)=χ_(p³)(t−x). Mark the embedded prime-field line F_p, and let d be its 0/1 indicator. Off that line,

    (Ad)_x = −a_p(E_x),     E_x: Y²=Norm_(F_(p³)/F_p)(T−x),

where a_p(E)=p+1−#E(F_p). The response is zero exactly on the line. There is also a literal quotient: the off-line vertices modulo the tournament automorphisms

    x ↦ x^p,     x ↦ u²x+r  (u∈F_p^×, r∈F_p)

are in bijection with the F_p-isomorphism classes of elliptic curves with no rational point of order two. It is **not** an identification of ordinary unmarked tournaments with elliptic curves. The prime line and subgroup are the needed marks.

## Character sum, exact weights, and converse

For every y∈F_(p³), χ_(p³)(y)=χ_p(Norm y), by the power formula for the norm and quadratic character. If x∈F_p the response is a full character sum of χ_p(t−x), so is zero. Otherwise the norm polynomial is the monic irreducible cubic with roots x,x^p,x^(p²). Counting the number of Y for each T gives the trace identity. The response is odd and nonzero: there are p terms of ±1 and no zero terms. This also corresponds to the irreducible cubic having no rational 2-torsion.

Frobenius rotates the three roots above each monic irreducible cubic. Replacing x by u²x+r changes the model by the Weierstrass isomorphism T↦u²T+r, Y↦u³Y. Conversely every isomorphism of such monic models preserving the point at infinity has this form: the general Weierstrass change has extra shear and translation in Y, which both vanish since the characteristic is odd and no Y terms occur. The same form follows by depressing both cubics into short Weierstrass form. These affine maps and Frobenius preserve the tournament and the marked line, so this is an orbit theorem on actual vertices, not just a matching statistic. Consequently for any nonzero t,

    #{x : (Ad)_x=t}
       = 3p(p−1) ∑_(F_p-isomorphism classes E with E(F_p)[2]=0, a_p(E)=−t)
                        1/|Aut_(F_p)(E)|,

where E(F_p)[2]=0 denotes only the identity. The weight follows by orbit-stabilizer in the group of the p(p−1) Weierstrass changes, then multiplying by the three cubic roots. Forgetting the elliptic isomorphism class loses twists and other trace coincidences: the signed trace alone is a coarser read.

A nonsquare multiplier in F_p reverses the Paley tournament and fixes the marked line as a set. On the elliptic orbit it is quadratic twisting, since its coordinate scale has square root only after the quadratic extension. It negates the trace; no off-line orbit is fixed because the trace is nonzero. This is a literal converse/twist bridge, with an explicit acting subgroup and sidecar.

## Closed class count and second moment

The total automorphism-weighted mass of these elliptic classes is (p+1)/3, since there are (p³−p)/3 monic irreducible cubics. The only non-generic automorphism weights can come from the short models with A=0 or B=0 in Y²=T³+A T+B, by the fourth/sixth-power scaling conditions. B=0 has a rational root, hence does not occur here. For p≡2 mod 3, A=0 is reducible as the cube map is bijective. For p≡1 mod 3 there are four j=0/no-2-torsion classes of weight 1/6: choose B noncube, then quotient by the sixth powers. The other classes have weight 1/2. Thus the quotient has exactly 2(p+1)/3 classes for p≡2 mod 3 or 2(p+5)/3 for p≡1 mod 3. The converse quotient makes them twist pairs.

The response mean over off-line vertices is zero, and its second moment there is exactly **p**. Indeed Paley orthogonality AᵀA=p³I−J gives energy p(p³−p), since d has p nonzero entries and their sum is p. The same matrix identity follows by the nontrivial two-point quadratic character sum (−1) and the diagonal count p³−1. So the inverse-automorphism-weighted second moment of these restricted elliptic traces is exactly p, without estimating the trace frequencies individually. The identity also gives this variance for the prime line in every odd extension degree >1; off-line vertices of minimal degree e then read the trace of Y²=(their degree-e minimal polynomial), since the norm is its odd power. Only e=3 gives this elliptic quotient.

A physical attachment difference can use this indicator (choose the two attachments opposite on the line and equal outside). A fixed attachment bit off the line is compatible. The result concerns this structured family of directions, not a support bound for all ternary attachment differences in extension fields.

**Dictionary entry.** Objects: marked prime line, automorphism orbits of vertices, curves over F_p with irreducible 2-division cubic. Operations: Paley signed adjacency against the line, then forgetting a root and an affine coordinate frame. Preserved: Frobenius trace and exact orbit weights. Lost: a marked root, affine frame, and—in the scalar response alone—the rest of the class. This is an explicit finite-field/elliptic link following the marked-observer Paley direction, distinct from the rank/Smith questions.

## Exact replay (Node.js)

```js
for(const p of [7,11,19]){
 const mod=x=>(x%p+p)%p, q=p**3;
 const ev=(a,b,c,t)=>mod(((t+a)*t+b)*t+c);
 const ir=[];
 const chi=Array(p).fill(-1);chi[0]=0;for(let t=1;t<p;t++)chi[t*t%p]=1;
 for(let a=0;a<p;a++)for(let b=0;b<p;b++)for(let c=0;c<p;c++){
  if(Array.from({length:p},(_,t)=>t).every(t=>ev(a,b,c,t)!==0))ir.push([a,b,c]);
 }
 const [a,b,c]=ir[0], enc=(a,b,c)=>a+p*b+p*p*c;
 function mul(x,y){
  const X=[x%p,Math.floor(x/p)%p,Math.floor(x/(p*p))],Y=[y%p,Math.floor(y/p)%p,Math.floor(y/(p*p))];
  const z=[0,0,0,0,0];
  for(let i=0;i<3;i++)for(let j=0;j<3;j++)z[i+j]+=X[i]*Y[j];
  for(let i=4;i>=3;i--){z[i-1]-=a*z[i];z[i-2]-=b*z[i];z[i-3]-=c*z[i];}
  return enc(mod(z[0]),mod(z[1]),mod(z[2]));
 }
 const squares=new Set(Array.from({length:q-1},(_,i)=>mul(i+1,i+1)));
 const H={},hist={},orbits=new Set();
 const bump=(O,k,w=1)=>O[k]=(O[k]??0)+w;
 for(let x=0;x<q;x++){
  let s=0;for(let t=0;t<p;t++){
   const y=x-x%p+mod(x%p-t);
   s+=y===0?0:squares.has(y)?-1:1; // chi_q(t-x)=-chi_q(x-t).
  }
  bump(H,s);
 }
 bump(hist,0,p);
 for(let [a,b,c] of ir){let s=0;for(let t=0;t<p;t++)s+=chi[ev(a,b,c,t)];bump(hist,s,3);}
 for(let A=0;A<p;A++)for(let B=0;B<p;B++){
  if(!Array.from({length:p},(_,t)=>t).every(t=>ev(0,A,B,t)!==0))continue;
  let rep=Infinity;
  for(let u=1;u<p;u++){const u2=u*u%p,u4=u2*u2%p,u6=u4*u2%p;rep=Math.min(rep,mod(A*u4)*p+mod(B*u6));}
  orbits.add(rep);
 }
 if(JSON.stringify(Object.entries(H).sort())!==JSON.stringify(Object.entries(hist).sort()))throw Error("histogram");
 if(orbits.size!==(p%3===1?2*(p+5)/3:2*(p+1)/3))throw Error("orbit count");
 if(Object.entries(H).reduce((s,[t,k])=>s+Number(t)**2*k,0)!==p*(q-p))throw Error("variance");
 console.log({p,vertices:q,classes:orbits.size,hist:H});
}
```

The p=7,11,19 checks independently construct F_(p³), compute the full signed line-sum histogram, enumerate the irreducible cubics by roots, count square-scale model orbits, and check the energy. The Weierstrass change used above is the standard [coordinate change](https://mathweb.ucsd.edu/~ebelmont/ec-notes.pdf#page=16); the orbit, tournament and variance statements follow here from elementary exact identities.
