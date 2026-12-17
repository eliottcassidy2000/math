# A single six-weight template covers more than 99.9999% of triangular cube orders

The [piecewise six-weight theorem](https://github.com/eliottcassidy2000/math/blob/c9bb41338cead1a10a6227bf48ca47086ed3366f/research/krawtchouk-six-fixed-complement-pair-one-error-shell-reads.md) already achieves the sharp budget at every triangular dimension m≥10. It chooses different interior degrees after testing m. Here we ask for **the same two interior degrees at all sizes**. The bank

    {0,1,6,7,m−1,m}

is certified for precisely 10,494,111,336,505,298,432 of the 10,494,118,956,176,920,064 classes in a particular CRT test on the triangular index t, m=t(t−1)/2. This certifies a density of about 99.9999274% of orders, with no height cutoff in those classes. The unfiltered bank also passes every triangular dimension from 10 to 703 by direct exact replay. The remaining CRT classes are not counterexamples.

## Reduce to two polynomial pairs

Use a shared nonzero signed amplitude, u=m−2j, ε=(-1)^j, and P_r=r!K_r. The four outside entries, up to known rescalings, are a, au, εau, εa. The sextic vanishes at no triangular shell and the septic at no noncentral triangular shell, by the [triangular specialization](https://github.com/eliottcassidy2000/math/blob/783f2322262d19125726f205057606c1c5cee3cf/research/krawtchouk-triangular-shell-six-seven-rigidity.md) of [Stroeker–de Weger, Theorems 7–8](https://math.deweger.net/papers/%5B29%5DStdW-EllCubic-ActaArith%5B1999%5D.pdf#page=19). Therefore the central same-address case, all same-address distinct-scale pairs, opposite shell-parity pairs and reflected pairs are covered by the complementary-pair argument. For the other pairs with equal shell parity, u≡v mod 4 and u²≠v². A violation of minimum distance 3 would require equality at both interior coordinates and in one of the two outside coordinate pairs.

Write H=u²+v², Z=uv, and let h_i=Σ_(j=0)^i u^j v^(i−j). The recurrence gives

    P_6(u)=u^6−A u^4+B u²+C,
    P_7(u)=u(u^6−D u^4+G u²+I),

    A=15m−40, B=45m²−210m+184, C=−15m(m−2)(m−4),
    D=21m−70, G=105m²−630m+784, I=−105m³+840m²−1764m+720.

* If the constant coordinates agree, the amplitudes agree. Divide the differences of P_6 and P_7 respectively by u²−v² and u−v. Both **E** equations must hold:
  H²−Z²−AH+B=0 and h_6−D h_4+G h_2+I=0.
* If the linear coordinates agree, neither address is zero. Subtract P_6(u)/u and P_6(v)/v, then multiply by uv/(u−v); subtract P_7(u)/u and P_7(v)/v, then divide by u²−v². Both **P** equations must hold:
  Z(h_4−A h_2+B)−C=0 and H²−Z²−DH+G=0.

These two types are kept separate across the entire CRT. A fake match of type E at one prime and type P at another does not block certification.

## Finite residue certificate for an unbounded set

For each modulus, enumerate residue pairs u,v for each triangular residue m. With modulus 256 require u,v of parity m and u≡v mod 4. The set of viable t for either pattern is periodic with period 512 at this modulus and with period p at each odd prime p. Count the classes admitting E locally, P locally, and both locally (not necessarily at the same u,v). The replay lists all counts. These periods are coprime: take products of the corresponding columns and apply inclusion-exclusion. The failure allowance of this *test* is exactly 7,619,671,621,632 classes, not the number of actual ambiguities. A genuine all-order result for this single template would still have to rule out integral points in the surviving systems. Six reads with case-dependent interiors are already known.

```js

function F(m,u,v){
 const H=u*u+v*v,Z=u*v,A=15*m-40,B=45*m*m-210*m+184,C=-15*m*(m-2)*(m-4),D=21*m-70,G=105*m*m-630*m+784,I=-105*m*m*m+840*m*m-1764*m+720;
 // consecutive homogeneous complete symmetric functions h_n(u,v)
 let h=[1,u+v];for(let i=2;i<=6;i++)h.push((u+v)*h.at(-1)-Z*h.at(-2));
 return [H*H-Z*Z-A*H+B,h[6]-D*h[4]+G*h[2]+I,Z*(h[4]-A*h[2]+B)-C,H*H-Z*Z-D*H+G];
}

function catalog(M){
 const L=M%2?M:2*M, ms=new Set(Array.from({length:L},(_,k)=>k*(k-1)/2%M)),E=new Set(),P=new Set();
 for(const m of ms)for(let u=0;u<M;u++)for(let v=0;v<M;v++){
  if(M%4===0&&(u%2!==m%2||(u-v)%4!==0))continue;
  const f=F(m,u,v);if(f[0]%M===0&&f[1]%M===0)E.add(m);
  if(f[2]%M===0&&f[3]%M===0)P.add(m);
 }
 let a=0,b=0,c=0;
 for(let t=0;t<L;t++){
  const m=t*(t-1)/2%M;
  a+=E.has(m);b+=P.has(m);c+=E.has(m)&&P.has(m);
 }
 return [M,L,a,b,c];
}
const mods=[256,7,11,13,17,19,23,29,31,37,41,43,47];
const table=mods.map(catalog);let L=1n,a=1n,b=1n,c=1n;
for(const [M,l,x,y,z] of table){L*=BigInt(l);a*=BigInt(x);b*=BigInt(y);c*=BigInt(z);}
console.log(table,[L,a,b,c,L-a-b+c].map(String), Number(L-a-b+c)/Number(L));

```

The direct finite replay below checks distance up to scaling for each pair (including same-address pairs with distinct amplitudes). It is independent of the residue sieve.

```js

function row(m,j,W){
 const N=BigInt(m),u=N-2n*BigInt(j),P=[1n,u];
 for(let r=1n;r<7n;r++)P.push(u*P.at(-1)-r*(N-r+1n)*P.at(-2));
 return W.map(r=>r===m?(j%2?-1n:1n):r===m-1?(j%2?-u:u):P[r]);
}
function maxAgree(x,y){
 let z=0,r=[];
 for(let i=0;i<x.length;i++){
  if(x[i]===0n&&y[i]===0n)z++;
  if(x[i]!==0n&&y[i]!==0n)r.push([x[i],y[i]]);
 }
 let b=0;for(const [u,v] of r)b=Math.max(b,r.filter(([U,V])=>V*u===U*v).length);
 return b+z;
}

let pairs=0;
for(let t=5;t<=38;t++){
 const m=t*(t-1)/2,W=[0,1,6,7,m-1,m];
 const R=Array.from({length:m+1},(_,j)=>row(m,j,W));
 for(let j=0;j<=m;j++){
   if(R[j].filter(x=>x!==0n).length<3)throw Error("scale");
   for(let k=0;k<j;k++){
     if(maxAgree(R[j],R[k])>3)throw Error("ambiguity "+[t,j,k]);pairs++;
   }
 }
}
console.log({pairs});
```
