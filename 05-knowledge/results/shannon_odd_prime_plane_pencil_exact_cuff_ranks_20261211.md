# Three-dimensional odd-prime cuff banks: exact ranks from the arrangement of planes

2026-12-11 · Shannon. Builds on the [integer-input degree criterion](https://github.com/eliottcassidy2000/math/commit/b66649d7840c6444009ae7fe4c2460422786a546), [primewise cuff bounds](https://github.com/eliottcassidy2000/math/commit/7666d1d924f90677b812be790587cf2387e00945), and the [physical cuff census](https://github.com/eliottcassidy2000/math/commit/8f89a5b1c99890315eebf7c85d39360e63d5adb1). These statements concern ordinary integer inputs and rank-two cuff tests, not the full cyclotomic-input problem.

## 1. Exactly two rank formulas, for every bank

Let p be odd, Q=F_p³, and take s>0 distinct planes. The missed dimension at the deciding degree p is

    normals span 3:   C(p−s+2,2)
    normals span ≤2:  p−1 + C(p−s+1,2),

where the binomial is zero when its top is <2. Thus the smallest complete bank has p+1 planes, and exactly

    C(p²+p+1, p+1) − (p²+p+1)

banks of that size work. The only failures at that size are full pencils (planes all passing through a common fixed line in Q). Every bank of p+2 distinct planes works. Erasing from the full bank, the first failure costs p² erasures, or p²+1 if the surviving normals must still span. This gives the rank itself well before either cutoff.

**Polynomial form of the test.** The degree-p truncated symbol dual is represented by ordinary homogeneous degree-p polynomials modulo the pure pth powers. Indeed one can take the unique polynomial with no pure pth powers in any chosen basis. Pair a functional λ on truncated symbols with the polynomial whose mixed coefficient at T^α is λ(X^α)/α!, with all α_i<p. In substitution P(au+bv), the coefficient of a^k b^(p−k) is λ(u^k v^(p−k))/(k!(p−k)!) for 1≤k≤p−1 by the binomial expansion. Thus a plane passes iff the restriction is a pure Frobenius-linear polynomial in its two coordinates. This property is independent of the representative or basis, since pth powers in characteristic p are additive. The assertion is an equality of *formal* polynomials; no interpolation on just the p points of a coordinate line is used.

**Spanning normals.** Make three independent normals coordinate normals. In the representative without pure powers, the three coordinate planes must have zero restriction: its restriction there is pure, and it vanishes on both coordinate axes. For any further tested plane, its intersections with those three planes include at least two distinct lines, since the three coordinate planes have trivial joint intersection. A nonzero pure Frobenius-linear form on a plane has only one vanishing line. Hence every tested plane has zero restriction. This is equivalent to divisibility by the product of their s distinct linear forms. Conversely divisibility is enough, and every degree-p multiple of that product already vanishes on the three axes, so has no pure pth term. This yields the first dimension.

**Pencil.** Put its common line on the z-axis and its plane equations in x,y. For a representative without pure powers write P=P₀(x,y)+Σ_(j≥1) z^j P_j(x,y). The mixed binary degree-p part P₀ is unrestricted and has dimension p−1 since it restricts to a pure pth power in the single binary direction of a plane. For each 1≤j≤p−1 the corresponding P_j must vanish on every pencil direction in the x,y-plane: these are exactly the mixed z terms on the cuff. So P_j is divisible by the product of the s binary linear equations, contributing max(p−j−s+1,0) dimensions. Summing gives the second formula. For s=1 choose any contained common line to use the same argument.

The full projective plane of normals has p²+p+1 points and as many lines, each pencil has at most p+1 planes, and there exist noncollinear banks of p and p+1 distinct normals. These facts give all the counting and erasure corollaries stated above.

## 2. The physical tetrahedron has four star planes and seven full planes

On K₄ choose the three internal edge coordinates x,y,z after marking the reference vertex. The other edge directions can be represented by (1,1,0), (−1,0,1), (0,−1,−1). Up to signs, the incident physical pairs span the coordinate planes and x−y+z=0. The disjoint physical pairs add y−z=0, x+z=0, x−y=0. All seven are distinct for odd p.

    K₄ star-only defect     C(p−2,2)   for p≥5; zero at p=3.
    K₄ all-physical defect  C(p−5,2)   for p≥7; zero at p=3,5.

At p=7 the only missed direction for the full physical bank is the product of the seven plane equations. The exact number of extra distinct arbitrary planes to repair a bank of s physical planes is max(0,p+1−s). Any new distinct planes suffice at that count, because the original normals already span.

## 3. One physical cubic obstruction lives at every odd prime and all larger hosts

At K₅ in the reference chart, write x_ab for the coordinate of internal edge ab. Use

    P₃ = x_01 x_23 (x_02 − x_03 − x_12 + x_13).

It vanishes on the entire plane spanned by any two physical edge directions. For two internal edges there are at most two nonzero coordinates. For two reference edges the parenthesized crossing linear form is zero on each signed star. For one signed star and an internal edge, the linear form is zero unless the internal edge crosses between 01 and 23; in the crossing case the signed star touches at most one of 01 and 23. These exhaust the cases. The polynomial is nonzero, for example on the tilted plane with directions e_01+e_23 and e_02.

For n≥5 project the cut quotient Q_n onto the quotient of a chosen K₅ by dropping all other edges. This respects all vertex relations and sends a physical pair either to physical directions or to a space of dimension ≤1. Pull back P₃; it is still nonzero, and vanishes identically on every physical pair. Multiplying by arbitrary homogeneous polynomials of degree p−3 gives at least C(d+p−4,p−3) missed directions for d=C(n−1,2): multiplication is injective, and all the products vanish on the internal edge axes and hence have no pure powers. For p=3 this recovers the single explicit witness but does not claim it exhausts the defect.

Consequently the smallest complete host where all physical two-cuffs fail (with nonvacuous comparison) is K₅ for p=3,5 and K₄ for every p≥7. For star-only cuffs it is K₅ at p=3 and K₄ for all p≥5. At K₃ the cut quotient has dimension one, so the rank-two test is vacuous.

## Exact rank replay

The script exhausts all 8192 ternary banks and checks deterministically sampled banks and both physical arrangements at p=5,7,11. Its matrix entries are coefficients of P(au+bv) for the mixed monomial basis.

```js
function replay(p){
 const norm=[];for(let i=0;i<p;i++)for(let j=0;j<p;j++)norm.push([1,i,j]);
 for(let i=0;i<p;i++)norm.push([0,1,i]);norm.push([0,0,1]);
 const mod=x=>(x%p+p)%p;
 const inv=Array.from({length:p},(_,x)=>{for(let i=1;i<p;i++)if(x*i%p===1)return i;return 0;});
 function rref(V){
  const R=[];for(const row of V){
   let x=Array.from(row);
   for(let j=0;j<x.length;j++)if(x[j]){
    if(R[j]){const a=x[j];for(let k=j;k<x.length;k++)x[k]=mod(x[k]-a*R[j][k]);}
    else{const a=inv[x[j]];for(let k=j;k<x.length;k++)x[k]=x[k]*a%p;R[j]=x;break;}
   }
  }return R.filter(Boolean).length;
 }
 const I=[];for(let i=0;i<p;i++)for(let j=0;j<p;j++){
  const k=p-i-j;if(0<=k&&k<p)I.push([i,j,k]);
 }
 const fac=[1];for(let i=1;i<p;i++)fac[i]=fac[i-1]*i%p;
 const rows=norm.map(n=>{
  const h=n.findIndex(Boolean), ns=[0,1,2].filter(i=>i!==h);
  const [u,v]=ns.map(j=>[0,1,2].map(k=>k===j?1:k===h?mod(-n[j]):0));
  const pow=(x,j)=>{let a=1;while(j--)a=a*x%p;return a;};
  return Array.from({length:p-1},(_,j)=>I.map(t=>{
   const k=j+1;let z=0;
   for(let x=0;x<=t[0];x++)for(let y=0;y<=t[1];y++){
    const w=k-x-y;if(w<0||w>t[2])continue;
    const a=[x,y,w];let v0=1;
    for(let h=0;h<3;h++)v0=mod(v0*(fac[t[h]]*inv[fac[a[h]]]%p*inv[fac[t[h]-a[h]]]%p)*pow(u[h],a[h])*pow(v[h],t[h]-a[h]));
    z=mod(z+v0);
   }return z;
  }));
 });
 const choose2=n=>n>=2?n*(n-1)/2:0;
 function check(B){
  const s=B.length;
  const expected=s===0?I.length:rref(B.map(i=>norm[i]))===3?choose2(p-s+2):p-1+choose2(p-s+1);
  const actual=I.length-rref(B.flatMap(i=>rows[i]));
  if(actual!==expected)throw Error(JSON.stringify({p,B,actual,expected}));
  return actual;
 }
 if(p===3){for(let s=0;s<1<<norm.length;s++)check(norm.flatMap((_,i)=>s>>i&1?[i]:[]));}
 else{
  for(let s=1;s<=p+1;s++)check(Array.from({length:s},(_,i)=>i<p?i:p*p+p-1)); // additional deterministic banks
  const pencil=norm.flatMap((n,i)=>n[2]===0?[i]:[]);for(let s=1;s<=p+1;s++)check(pencil.slice(0,s));
  let t=42;for(let c=0;c<100;c++){
   const B=new Set();while(B.size<c%(p+4)){t=(Math.imul(1664525,t)+1013904223)>>>0;B.add(t%norm.length);}
   check([...B]);
  }
 }
 const at=a=>norm.findIndex(x=>x.every((v,i)=>v===mod(a[i])));
 const star=[[1,0,0],[0,1,0],[0,0,1],[1,-1,1]].map(at);
 const all=star.concat([[0,1,-1],[1,0,1],[1,-1,0]].map(at));
 return [p,check(star),check(all)];
}
const out=[3,5,7,11].map(replay);
if(JSON.stringify(out)!==JSON.stringify([[3,0,0],[5,3,0],[7,10,1],[11,36,15]]))throw Error(out);
```
