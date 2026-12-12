# Distinct-prime hidden torsion moves give a commuting Paley grid

The [dyadic Paley isogeny ladder](https://github.com/eliottcassidy2000/math/commit/a369c02b5990a24ba5bc4871efc07f333d5da5cf) upgrades to a grid of physical isogenies at any finite set of distinct primes. In particular three axes produce the six comparison words of a hexagon, with equal *maps*, not just the same output trace.

Take M divisible by 4, and choose a prime p≡1+M² modulo M² rad(M). There are infinitely many such primes by Dirichlet. All primes ell dividing M are distinct from p, and v_ell(p−1)=2 v_ell(M). For each m dividing M and divisible by 4, the grid has a curve with
```
trace = 2,  full rational group C_m × C_((p−1)/m),
edge m -> m/ell given by a rational ell-isogeny, if 4|m/ell.
```
Each grid curve is realized by a literal K4 Paley quartet. Vertices at different grid addresses have different rational group types though all their full extension traces agree.

## Independent local moves on one globally fixed curve

Start in the trace-2 class with actual endomorphism ring Z[theta], theta=(F−I)/M and theta²=−(p−1)/M², as permitted by [Waterhouse's ordinary order realization](https://www.numdam.org/article/ASENS_1969_4_2_4_521_0.pdf). As before the entire rational group is C_M × C_((p−1)/M). For each ell|M, the normalized local return (F−I)/ell^j is nonscalar modulo ell at its initial depth j=v_ell(M). If it were scalar, theta would be congruent modulo ell on the local Tate lattice to an integer c, and (theta−c)/ell would factor through [ell] on the actual curve, contrary to Z[theta].

At a step in the ell-chart, choose a one-dimensional subspace of E[ell] that is not stable under the *normalized* return B=(F−I)/ell^j mod ell. It is nevertheless a rational kernel, since F itself is the identity modulo ell. After quotient by that line the new normalized return is
```
[[ell a, ell² b], [c, ell d]],   with c a unit,
```
in the enlarged lattice basis (where B originally has rows (a,b),(c,d)). Thus the largest full rational ell-power drops by one and the new normalized step remains nonscalar. All other primary Tate lattices are unchanged, because the isogeny degree is a unit there. The order p−1 and the full rational layer in each prime then fix the two invariant factors displayed above. At every node there is full rational 4-torsion, so the same all-square pole from the dyadic note converts the elliptic curve to a Paley four-card.

## Coherence keeps the kernels, not just the count

Once, on the initial curve, choose a pure chain for each prime ell. Pull its kernels back to an increasing filtration H_(ell,a) on this one curve. For a grid index a, quotient by sum_ell H_(ell,a_ell). Distinct primary subgroups form an internal direct sum, so every ordering of the successive quotients gives this same marked quotient map, up to the canonical isomorphism of its target. The quotient of the initial curve by the sum is the universal property that identifies the maps; equality of point counts alone would not prove this. The horizontal and vertical kernel choices inside a given primary chain remain marked. Arbitrary alternate choices at the same prime need not lead to the same node.

## Literal square: 2 and 3 over F_577

Start from y²=x³−x (Legendre parameter 2 after translating), with kernel generators (1,0) and (49,323). Use [Vélu's formulas](https://aghitza.github.io/publications/translation-velu.pdf) to transport the other generator along whichever quotient is made first. In short Weierstrass coordinates, the four (A,B) pairs are
```
base (576,0),  after 2 (566,563),  after 3 (104,418),  endpoint (390,53).
```
All four groups have order 576; their subgroups killed by 24 have orders 576,288,192,96, giving smaller invariant factors 24,12,8,4. The replay compares the two composite maps pointwise on all 576 rational points, yielding exact agreement in the literal final coordinates. The four K4 cards are {0,192,288,576}, {0,192,280,297}, {0,157,293,362}, and {0,25,44,152}.

```js
function replay(){
const p=577,V=Array.from({length:p},(_,i)=>i),m=x=>(x%p+p)%p,rt=V.map(()=>-1),I=V.map(()=>0);
for(const x of V)rt[m(x*x)]=x;
for(const x of V.slice(1))I[x]=V.find(y=>m(x*y)===1);
const eq=(a,b)=>String(a)===String(b);
function add(E,P,Q){
 if(!P)return Q;if(!Q)return P;
 const [x,y]=P,[z,w]=Q;
 if(x===z&&m(y+w)===0)return null;
 const s=x===z?m((3*x*x+E[0])*I[m(2*y)]):m((w-y)*I[m(z-x)]),r=m(s*s-x-z);
 return [r,m(s*(x-r)-y)];
}
function times(E,P,n){let R=null;while(n){if(n%2)R=add(E,R,P);P=add(E,P,P);n=Math.floor(n/2);}return R;}
function pts(E){const result=[null];for(const x of V){const y=rt[m(x*x*x+E[0]*x+E[1])];
 if(y>=0){result.push([x,y]);if(y)result.push([x,m(-y)]);}}return result;}
function q(E,P,l){
 const K=Array.from({length:l-1},(_,i)=>times(E,P,i+1));
 const A=m(E[0]-5*K.reduce((z,[x])=>z+m(3*x*x+E[0]),0));
 const B=m(E[1]-7*K.reduce((z,[x])=>z+m(5*x*x*x+3*E[0]*x+2*E[1]),0));
 function map(R){
  if(!R||K.some(T=>eq(T,R)))return null;
  let [x,y]=R;
  for(const T of K){const U=add(E,R,T);x+=U[0]-T[0];y+=U[1]-T[1];}
  return [m(x),m(y)];
 }
 return {E:[A,B],map};
}
const killed=(E,n)=>pts(E).filter(P=>!times(E,P,n)).length;
function card(E){
 const R=V.filter(x=>m(x*x*x+E[0]*x+E[1])===0);
 if(R.length!==3)throw Error("not split");
 const h=V.find(x=>R.every(e=>rt[m(x-e)]>0)),Q=[0,...R.map(x=>I[m(x-h)])].sort((a,b)=>a-b);
 if(Q.some((x,i)=>Q.slice(i+1).some(y=>rt[m(y-x)]<0)))throw Error("not clique");
 return Q;
}
for(let l=2;l<p;l++){
 const s=m((1+l)*I[3]),E=[m(l-3*s*s),m(s*(s-1)*(s-l))],P=pts(E);
 if(P.length!==576||P.some(T=>times(E,T,24)))continue;
 const A=P.find(T=>T&&!times(E,T,2)&&killed(q(E,T,2).E,24)<576);
 const B=P.find(T=>T&&!times(E,T,3)&&killed(q(E,T,3).E,24)<576);
 const X=q(E,A,2),Y=q(E,B,3),Z=q(X.E,X.map(B),3),W=q(Y.E,Y.map(A),2);
 if(!eq(Z.E,W.E)||P.some(T=>!eq(Z.map(X.map(T)),W.map(Y.map(T)))))throw Error("square");
 return {l,A,B,base:E,after2:X.E,after3:Y.E,end:Z.E,cards:[E,X.E,Y.E,Z.E].map(card),orders:[E,X.E,Y.E,Z.E].map(U=>pts(U).length),killed24:[E,X.E,Y.E,Z.E].map(U=>killed(U,24))};
}
throw Error("no witness");
}
console.log(replay());
```

This is a finite-field instance of a coherent distinct-prime square and hexagon, not a descent construction between different characteristics or an absolute shtuka.
