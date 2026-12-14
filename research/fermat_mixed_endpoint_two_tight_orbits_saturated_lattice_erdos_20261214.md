# The two tight 169-slot Fermat traces have no linear congruence obstruction

The [169-slot integer orbit-count certificate](https://github.com/eliottcassidy2000/math/blob/4171bba8af05a7f0871903f1a78847564fdab84e/research/fermat_mixed_endpoint_orbit_relaxation_exact_169_20261214.md) leaves exactly one surplus separation in each of two opposite-residue pair orbits. A genuine bank with that occupancy would have to realize distance 81 at 104 translates and 82 at one translate of each pair, independently. The tight pairs are (4,582) and (5,1163), translating both endpoints by 12 modulo 1260.

**Result.** For these two named pair orbits and all 24 raw-slot occupancies, the only integer linear image constraints are the two orbit-sum identities. This is true after removing the 21 mandatory slots from the available columns and charging their contributions separately. In particular, any choice of the two exceptional translate positions admits an integer solution *if signed and repeated column coefficients are allowed*. It admits a formal solution modulo every modulus. This is not a physical bank and does not rule out obstructions that use positivity, the binary bounds, or additional named pair orbits.

## Proof

The full output vector records 24 optional raw-orbit counts, then 105 named distances for each of the two traces. Each physical raw-slot column has one occupancy mark and binary contributions to both traces. The sum of the 105 outputs for a given trace is a fixed integer linear combination of the 24 occupancy coordinates, because every member of a raw orbit contributes the same total under all translates. Thus delete the last translated distance in each trace. Retaining the other 232 coordinates identifies the integer solutions of the two sum identities with `Z^232`, with an integer inverse reconstructing both last distances.

On the reduced integer column matrix, greedily choose a basis over F₂ from increasing raw slots, and again from decreasing raw slots. Each gives a square 232×232 minor. Fraction-free elimination gives two nonzero determinants with gcd **1**. The index of the generated column lattice divides the absolute determinant of each square sublattice, hence divides 1. The reduced matrix is therefore surjective over the integers. For the specified 169-slot occupancy, putting the single spike anywhere in either trace meets the two orbit sums (after subtracting the marked contribution), so all 105² placements belong to that integer image.

This removes a tempting proof route: stronger arithmetic on only those traces cannot give a linear congruence contradiction, even if it combines all moduli. It does **not** justify dropping those constraints from a binary search. Their main power lies in the allowed coefficient interval and their coupling to other near-tight traces.

## Replay

The two exact determinant lengths are 144 and 143 decimal digits. The replay produces them and checks their gcd.

```js
function sqpow(a,n,p){let z=1%p;for(;n;n=Math.floor(n/2),a=a*a%p)if(n%2)z=z*a%p;return z;}
function board(p,o,n){
 const a=sqpow(2,sqpow(2,n-1,o),p),C=sqpow(2,2*n+3,p);
 return [a,C];
}
function bits(p,o,n,S){
 const [a,C]=board(p,o,n),F=(a*a+1)%p,r=new Uint32Array(Math.ceil(p/32));
 for(let k=0,x=(a+1)%p;k<p;k++,x=(x+C)%p)if(S[(x*x%p-F+p)%p])r[k>>5]|=1<<(k%32);
 return r;
}
function pop(x){x-=x>>>1&0x55555555;x=(x&0x33333333)+(x>>>2&0x33333333);return ((x+(x>>>4)&0x0f0f0f0f)*0x01010101)>>>24;}




const A=[513,724,2491,2255,1921,736,1336,1242,2493,79,911,453,1906,1517,31,2131,1623,2312,2096,2513,961];

const p=2521,S=new Uint8Array(p);for(let i=0;i<p;i++)S[i*i%p]=1;
const U=Array.from({length:1260},(_,i)=>bits(p,1260,i+8,S)),get=(a,k)=>a[k>>5]>>>(k&31)&1;
const g=sqpow(4,12,p),seen=new Uint8Array(p),orbs=[];
for(let k=1;k<p;k++)if(!seen[k]){let j=k,o=[];do{seen[j]=1;o.push(j);j=j*g%p;}while(j!==k);orbs.push(o);}
const counts=[3,8,1,7,6,9,9,3,3,8,7,4,6,9,4,9,6,9,7,6,4,7,6,7],req=81*105;
const fs=A.reduce((z,k)=>(z.add(k),z),new Set), base=orbs.map(o=>o.filter(k=>fs.has(k)).length);

const F=232, ps=[[4,582],[5,1163]], idx=new Map();
orbs.forEach((O,i)=>O.forEach(k=>idx.set(k,i)));
const Key=[], masks=[], vectors=[];
for(let k=1;k<p;k++)if(!fs.has(k)){
 const v=new Uint8Array(F);v[idx.get(k)]=1;
 for(let e=0;e<2;e++)for(let t=0;t<104;t++){
  const [i,j]=ps[e];v[24+104*e+t]=get(U[(i+12*t)%1260],k)^get(U[(j+12*t)%1260],k);
 }
 let z=0n;for(let i=0;i<F;i++)if(v[i])z|=1n<<BigInt(i);
 Key.push(k);masks.push(z);vectors.push(v);
}
function basis(order){
 const B=Array(F).fill(0n),Q=[];
 for(const k of order){
  let x=masks[k];
  while(x){const i=x.toString(2).length-1;if(B[i])x^=B[i];else{B[i]=x;Q.push(k);break;}}
  if(Q.length===F)return Q;
 }throw Error("rank");
}
function determinant(J){
 const A=Array.from({length:F},(_,i)=>J.map(j=>BigInt(vectors[j][i])));
 let prev=1n,sgn=1n;
 for(let k=0;k<F-1;k++){
  if(!A[k][k]){
   let h=k+1;while(h<F&&!A[h][k])h++;if(h===F)return 0n;
   [A[k],A[h]]=[A[h],A[k]];sgn=-sgn;
  }
  const d=A[k][k];
  for(let i=k+1;i<F;i++){const a=A[i][k];for(let j=k+1;j<F;j++)A[i][j]=(d*A[i][j]-a*A[k][j])/prev;A[i][k]=0n;}
  prev=d;
 }
 return sgn*A[F-1][F-1];
}
function gcd(a,b){if(a<0)a=-a;if(b<0)b=-b;while(b)[a,b]=[b,a%b];return a;}
let d=0n;
const out=[];
for(let rot=0;rot<6&&d!==1n;rot++){
 const O=Array.from({length:Key.length},(_,i)=>(Math.floor(rot/2)*137+i)%Key.length);
 if(rot%2)O.reverse();
 const J=basis(O), v=determinant(J);
 d=gcd(d,v);out.push({rot,first:Key[J[0]],det:v.toString(),g:d.toString()});
}
if(out.length!==2||d!==1n)throw Error("integer column lattice");
console.log(out);
```
