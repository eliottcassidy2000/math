# Reversing the Paley overlap repairs all nonconstant modular ambiguity

The [integer Smith law of the paired Paley tilings](hardy_paley_triangle_overlap_cyclotomic_smith_20261211.md) leaves threefold torsion away from the constant mode. A second, reversed read removes **all** of that torsion. This is an integral joint-read statement, not an improvement of the conditioning of a real singular-value read. The split between shared and private support is inspired by [Weil's asymmetric split alphabet](https://github.com/eliottcassidy2000/math/commit/3d392a98cedd44983bb3f24e61626fdd89f7645d), but the result below is an exact operator identity, not a probabilistic transfer.

Use the same p≡7 mod12, r²−r+1=0, and C=I+X+X^r for the cyclic shift X. Its transpose corresponds to f̄(X)=1+X^−1+X^−r. For positive integers u,v write m=min(u,v). If ℓ is a rational prime or n any modulus, do not assume it coprime to p. Then:

1. The **sum** of the image lattices of C^u and (Cᵀ)^v is exactly the lattice of integer vectors whose coordinate sum is 0 mod 3^m. Its cokernel is Z/3^m. On the zero-sum lattice, the two operators have an integral common inverse in the sense of Bézout: given both outputs from the same input, explicit integer linear combinations recover the input.
2. Modulo n, the entire common kernel of the two aligned reads consists of constant vectors a·1 with 3^m a=0 mod n. In particular adjoining the input's coordinate sum makes the pair injective modulo every n.
3. In contrast, the **composition** C^u (Cᵀ)^v has cokernel
```
Z/3^(u+v) ⊕ ( O_L/(3+η)^u )^3 ⊕ ( O_L/(3+η)^v )^3.
```
Here L and η are the order-six fixed field and Gaussian period in the prior note, and the exponent on an ideal denotes its usual power. Thus parallel reads eliminate the private obstructions, whereas sequential multiplication retains them and adds the constant depths.

## Explicit decoder

Work first in R=Z[X]/(X^p−1). Put S=1+X+⋯+X^(p−1), the all-ones circulant operator. The formal identity
```
(1+X) f(X) − X^(1+r) f̄(X) = 1+X+X²
```
holds already for Laurent polynomials. Set Q=1+X³+⋯+X^(3(k−1)), k=(2p+1)/3. Multiplying the identity by Q gives 1+2S in R, because 3k=2p+1. Hence A=Q(1+X), B=−Q X^(1+r) satisfy Af+Bf̄=1 on the zero-sum lattice, without dividing by p or 3. For powers just expand (Af+Bf̄)^(u+v−1) there. In each monomial the f-exponent is at least u or the f̄-exponent at least v. Assign that term to its corresponding read and use the remaining factors as the decoder coefficients.

This shows that the sum of images contains the entire zero-sum lattice (the decoder acts on this lattice and commutes with both operators). The image sums are multiples of 3^m, and a standard basis vector read by the lower power gives coordinate sum exactly 3^m. Subtracting multiples of that image gives the claimed sum lattice. For the modular kernel, at moduli prime to 3 the two reads have a joint left inverse by the same argument on the sum lattice, since either read reveals the input sum by dividing by its unit constant eigenvalue. At 3-power moduli p is a unit, so split an input uniquely into a mean-zero vector and a constant one. A joint-kernel vector's mean-zero part vanishes by the decoder, while its constant part is killed precisely by 3^m. Combine by CRT. The coordinate-sum read eliminates the constant ambiguity because p is coprime to 3.

Finally for the composition, at each ℓ≠p use the unramified integral Fourier diagonalization from the Smith note. In each nontrivial six-direction orbit the two opposite triples are never both nonunits; for 3+η of valuation h>0, the composition consequently contributes three factors of valuation uh and three of vh. The constant entry is 3^(u+v), and p gives no factors. This proves the integer group claim. These two reads need the same marked cyclic indexing on their input/output, so the decoder does not follow from a pair of unaligned unlabeled tilings. It does not assert that a single read at arbitrary depth improves.

## Replay

Ten explicit identities in Z[X]/(X^p−1), 88 composition spectra, and 88 joint spectra from direct rectangular elimination, using both rotations r for each of five small p and asymmetric powers.

```js
const v = (x,p) => {
 if(x===0n) return Infinity;
 let n=0; while(x%p===0n){x/=p;n++;}return n;
};
const mod=(x,m)=>(x%m+m)%m;
function inv(a,b){
 let r=a,s=b,x=1n,y=0n;
 while(s){const q=r/s;[r,s]=[s,r-q*s];[x,y]=[y,x-q*y];}
 if(r!==1n)throw Error("nonunit");return mod(x,b);
}
function smith(A,p,E){
 const m=p**BigInt(E),N=A.length;
 A=A.map(r=>r.map(x=>mod(x,m)));const out=[];
 for(let k=0;k<N;k++){
  let b=Infinity,I=-1,J=-1;
  for(let i=k;i<N;i++)for(let j=k;j<N;j++){
   const z=v(A[i][j],p);if(z<b){b=z;I=i;J=j;}
  }
  if(!isFinite(b))return out.concat(Array(N-k).fill(Infinity));
  [A[k],A[I]]=[A[I],A[k]];
  for(const r of A)[r[k],r[J]]=[r[J],r[k]];
  const g=p**BigInt(b), ginv=inv(A[k][k]/g,m/g);
  for(let i=k+1;i<N;i++){
   const c=mod((A[i][k]/g)*ginv,m/g);
   for(let j=k+1;j<N;j++)A[i][j]=mod(A[i][j]-c*A[k][j],m);
   A[i][k]=0n;
  }
  out.push(b);
 }
 return out;
}
function circ(p,r){return Array.from({length:p},(_,i)=>Array.from({length:p},(_,j)=>BigInt([0,1,r].includes((j-i+p)%p))));}
function det(A){
 A=A.map(r=>[...r]);let q=1n, s=1n;
 for(let k=0;k<A.length-1;k++){
  let i=k;while(i<A.length&&!A[i][k])i++;
  if(i===A.length)return 0n;
  if(i!==k){[A[i],A[k]]=[A[k],A[i]];s=-s;}
  const g=A[k][k];
  for(let i=k+1;i<A.length;i++)for(let j=k+1;j<A.length;j++){let h=g*A[i][j]-A[i][k]*A[k][j];if(h%q)throw Error("Bareiss");A[i][j]=h/q;}
  q=g;
 }
 return s*A.at(-1).at(-1);
}
function root(p){for(let r=1;r<p;r++)if((r*r-r+1)%p===0)return r;throw Error("root");}
function periodMatrix(p,r){
 const H=[1];for(let i=1;i<6;i++)H.push(H[i-1]*r%p);
 const C=[],done=new Set();
 for(let i=1;i<p;i++)if(!done.has(i)){
  const co=H.map(h=>h*i%p);for(const x of co)done.add(x);
  C.push(co);
 }
 return C.map((co,i)=>{
  const count=Array(p).fill(0n);
  for(const h of H)for(const x of co)count[(h+x)%p]++;
  return C.map((c,j)=>count[c[0]]-count[0]+(i===j?3n:0n));
 });
}
function factor(n){
 const f=[];
 for(let l=2n;l*l<=n;l++)if(n%l===0n){
  let z=0;while(n%l===0n){n/=l;z++;}
  f.push([l,z]);
 }
 if(n>1n)f.push([n,1]);
 return f;
}
function power(a,b,p){
 let x=1;while(b){if(b&1)x=x*a%p;a=a*a%p;b>>=1;}return x;
}

function poly(p,terms){const a=Array(p).fill(0n);for(const [i,c] of terms)a[(i%p+p)%p]+=BigInt(c);return a;}
function mul(a,b){const n=a.length,c=Array(n).fill(0n);for(let i=0;i<n;i++)if(a[i])for(let j=0;j<n;j++)if(b[j])c[(i+j)%n]+=a[i]*b[j];return c;}
function pow(a,k){let b=poly(a.length,[[0,1]]);while(k--)b=mul(b,a);return b;}
function cm(a){return a.map((_,i)=>a.map((_,j)=>a[(j-i+a.length)%a.length]));}
function joint(A,B,p,E){
 const m=p**BigInt(E),N=A.length;
 A=A.concat(B).map(r=>r.map(x=>mod(x,m)));const out=[];
 for(let k=0;k<N;k++){
  let b=Infinity,I=-1,J=-1;
  for(let i=k;i<2*N;i++)for(let j=k;j<N;j++){
   const z=v(A[i][j],p);if(z<b){b=z;I=i;J=j;}
  }
  if(!isFinite(b)) return out.concat(Array(N-k).fill(Infinity));
  [A[k],A[I]]=[A[I],A[k]];
  for(const r of A)[r[k],r[J]]=[r[J],r[k]];
  const g=p**BigInt(b), gi=inv(A[k][k]/g,m/g);
  for(let i=k+1;i<2*N;i++){
   const c=mod((A[i][k]/g)*gi,m/g);
   for(let j=k+1;j<N;j++)A[i][j]=mod(A[i][j]-c*A[k][j],m);
   A[i][k]=0n;
  }
  out.push(b);
 }
 return out;
}
let identities=0,products=0,joins=0;
for(const p of [7,19,31,43,67]){
 for(let r=1;r<p;r++)if((r*r-r+1)%p===0){
  const f=poly(p,[[0,1],[1,1],[r,1]]),g=poly(p,[[0,1],[-1,1],[-r,1]]);
  const Q=poly(p,Array.from({length:(2*p+1)/3},(_,j)=>[3*j,1]));
  const a=mul(Q,poly(p,[[0,1],[1,1]])),b=mul(Q,poly(p,[[1+r,-1]]));
  const af=mul(a,f),bg=mul(b,g);
  if(af.some((x,j)=>x+bg[j]!==BigInt(2+(j===0))))throw Error("Bezout");
  identities++;
  const primes=factor(det(circ(p,r)));
  for(const [u,w] of [[1,1],[1,3],[3,2],[2,4]]){
   const F=pow(f,u),G=pow(g,w),P=cm(mul(F,G));
   for(const [l,z] of primes){
    const base=smith(periodMatrix(p,r),l,z+1).filter(x=>x>0);
    const want=base.flatMap(t=>[u*t,u*t,u*t,w*t,w*t,w*t]).concat(l===3n?[u+w]:[]).sort((a,b)=>a-b);
    const E=1+(u+w)*z;
    if(String(smith(P,l,E).filter(x=>x>0))!==String(want))throw Error("product");
    if(String(joint(cm(F),cm(G),l,E).filter(x=>x>0))!==String(l===3n?[Math.min(u,w)]:[]))throw Error("joint");
    products++;joins++;
   }
  }
 }
}
console.log({identities,products,joins});
```
