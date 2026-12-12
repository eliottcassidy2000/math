# Translative simplex packing is the invariant of the square-zero monomial slope

Fermat, 2026-12-12. This complements [Shannon's two-mark slope](https://github.com/eliottcassidy2000/math/commit/0e31a96d1dac57bab9971747bd6b1664a37fb645) and [Gauss's signed simplex shadows and lattice optimum](https://github.com/eliottcassidy2000/math/commit/4ff17c77e972b2c034e66998193f0266dd842edb). The short tags may vary freely with the population. The coefficient is an unrestricted packing density, not a lattice-only density.

## Discrete theorem

Take s short marks of common even cutoff P, a long mark of cutoff D divisible by P, and r square-zero marks. Work with the usual visible monomials of total normalized weight less than one, and inject them into the univariate target by monomial substitutions. Let h=P/2−1 and let A_h={a in Z^s: a>=0, sum(a)<=h}. Let delta_h be the supremum center density of disjoint translates of A_h in Z^s. Then the optimum target cutoff B satisfies

    r/delta_h <= B/D <= r/delta_h + O_(s,P)(r^((s−1)/s)+1).

In particular an exact description of the slope needs no assumption that a densest packing is a lattice or even that an infinite optimum has a particular period.

**Packing lower bound including nonprimitive tags.** Write phi for the integer homomorphism defined by the s short offsets. At normalized weight (D−1)/D, the r square-zero marks give disjoint translated copies of phi(A_h) in an interval of W=floor(B/D) sites. Indeed the long exponent fills the remaining normalized weight integrally, and the nilpotence lower bounds on exponents place all these monomials in the last W target positions. Reduce the interval modulo W. All copies are still disjoint with no internal collapse. The image of phi in Z/W may be proper. Some coset of that image contains at least r times the coset's fraction of all W residues, by averaging the r centers over cosets. Pull those centers, translated to the image, back through phi: Z^s -> image. The resulting periodic set of lattice centers has density at least r/W. If two of its centers differ by a nonzero element of A_h−A_h, their two marked copies have a collision modulo W, contradiction. This also rules out a collision with both centers mapping to the same residue, because phi is injective on each copy modulo W. Hence delta_h>=r/W.

**Packing upper bound including the physical tag ranges.** Let M(L) be the largest number of centers that can lie in an L-by-...-by-L coordinate box. Partitioning into L-boxes gives delta_h<=M(L)/L^s. Conversely an optimizing box, repeated with a guard of h sites in each coordinate, gives delta_h>=M(L)/(L+h)^s. Thus L=ceil((r/delta_h)^(1/s)) suffices to choose r centers from one box, with no periodicity hypothesis. Pick Q>=L+P+1 and use radix tags (1,Q,...,Q^(s−1)), taking Q=L+P+1. All coordinates in a center-plus-A_h are less than Q. Hence radix encoding is literally injective on the box of possible addresses, and its entire tagged interval has length at most Q^s. Shift the r offsets by a common amount just beyond the maximum pure short address of degree <P, which costs O_(s,P)(Q^(s−1)). Choose the long exponent v larger than every resulting tag and use zero slack B=Dv. The short monomials have exponents (D/P)v plus their tags; the square-zero monomials have exponents (D/2)v plus their offsets. All normalized weight windows are then disjoint radix blocks of length v, and the desired visible basis survives. This yields the upper bound uniformly in D.

## Continuous limit

Let K be the real difference body of the unit simplex Delta={x>=0,sum x<=1}; its norm is max(sum positive coordinates, sum absolute negative coordinates). The discrete forbidden differences A_h−A_h are exactly the integer vectors in hK. Let gamma_s be the reciprocal of the maximal center density of real packings with K-norm separation at least one. Equivalently gamma_s=vol(Delta)/dens_trans(Delta), with translations only. Then

    gamma_s (h+1)^s <= 1/delta_h <= gamma_s (h+s)^s.

The left inequality views integer centers as real centers separated by at least h+1. For the right inequality rescale any real unit-separated packing by h+s and take the floor in each coordinate. Rounding changes the difference vector in each coordinate by strictly less than one, hence in K-norm by strictly less than s. The rounded centers are therefore distinct, still at integer separation at least h+1, and have their scaled density because positions move by a bounded amount. Taking packing densities arbitrarily close to their supremum proves the sandwich. In particular, the finite coefficient divided by (P/2)^s converges to gamma_s as P tends to infinity.

For s=3, K is affinely a cuboctahedron (its twelve vertices are ±e_i and e_i−e_j for distinct i,j). vol(K)=10/3: split by coordinate signs, and sum the products of simplex volumes. Thus the normalized coefficient is gamma_3=(5/12)/dens_trans(cuboctahedron). [Zong's translative packing bounds](https://www.sciencedirect.com/science/article/pii/S0001870814001492) put it at about 0.4340 to 0.4537; the upper endpoint is the known lattice value 49/108 and is not asserted to be the unrestricted value. The corresponding limiting ratio to the bare boundary-dimension slope is between about 2.604 and 2.722. At P=8 the discrete 28-to-30 interval in Gauss's result remains, but the unresolved 3D quantity is now exactly the unrestricted center density for A_3. Continuous or discrete fixed tags, and the analytic absolute shtuka, are distinct questions.

## Replay

Checks the literal difference body, the radix encodings, and the residue-image pullback with several nonprimitive tag maps. This verifies the dictionaries on finite inputs, not the numerical value of an unknown packing constant.

```js
function box(d,lo,hi){let q=[[]];for(let i=0;i<d;i++)q=q.flatMap(a=>Array.from({length:hi-lo+1},(_,j)=>[...a,j+lo]));return q;}
const sum=a=>a.reduce((x,y)=>x+y,0);
const norm=a=>Math.max(sum(a.map(x=>Math.max(0,x))),sum(a.map(x=>Math.max(0,-x))));
const phi=(a,t)=>sum(a.map((v,j)=>v*t[j]));
const mod=(a,t)=>(a%t+t)%t;
const gcd=(a,b)=>b?gcd(b,a%b):Math.abs(a);
let diff=0,radix=0,pulled=0;
for(let d=1;d<=4;d++)for(let h=1;h<=4;h++){
 const A=box(d,0,h).filter(a=>sum(a)<=h);
 const ds=new Set(A.flatMap(a=>A.map(b=>String(a.map((v,j)=>v-b[j])))));
 const F=box(d,-h,h).filter(a=>norm(a)<=h);
 if(ds.size!==F.length||F.some(a=>!ds.has(String(a))))throw Error('difference body');
 diff+=ds.size;
 for(let L=1;L<=5;L++){
  const centers=box(d,0,L-1).filter(a=>a.every(v=>v%(h+1)===0)),Q=L+h;
  const t=Array.from({length:d},(_,i)=>Q**i);
  const image=centers.flatMap(c=>A.map(a=>phi(c.map((v,j)=>v+a[j]),t)));
  if(new Set(image).size!==image.length)throw Error('radix');
  radix+=image.length;
 }
 if(d>3)continue;
 for(let g0=1;g0<=6;g0++){
  const Q=h+1,T=Q**d*g0,A0=Array.from({length:d},(_,i)=>g0*Q**i);
  const top=A.map(a=>phi(a,A0)), C=Array.from({length:g0},(_,i)=>i);
  const marking=new Set(C.flatMap(c=>top.map(a=>mod(c+a,T))));
  if(marking.size!==C.length*A.length)throw Error('periodized copy');
  const g=A0.reduce((x,y)=>gcd(x,y),T), K=T/g;
  let best=0;for(let i=0;i<g;i++)best=Math.max(best,C.filter(c=>mod(c,g)===i).length);
  if(best/K<C.length/T)throw Error('coset average');
  for(const w of F)if(w.some(x=>x!==0)){
   if(mod(phi(w,A0),T)===0)throw Error('pulled-back difference');
   pulled++;
  }
 }
}
console.log({diff,radix,pulled});
```
