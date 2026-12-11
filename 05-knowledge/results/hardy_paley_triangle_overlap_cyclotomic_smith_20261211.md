# The integer overlap of two Paley tilings is three copies of a cyclotomic quotient

[Littlewood's paired directed-triangle decompositions](https://github.com/eliottcassidy2000/math/blob/32ed2405eb42d0892de009b45479f176aab76bb4/05-knowledge/results/littlewood_paley_triangle_overlap_eisenstein_cm_20261211.md) give a binary overlap block on p points, where p≡7 mod 12 is prime. Its three offsets are 0,1,r, with r²−r+1=0 modulo p. Littlewood reads its real singular spectrum through the Eisenstein lattice and a CM elliptic trace. The **entire integer cokernel** has a complementary exact description.

Let ζ be a primitive pth root of unity. Put H=⟨r⟩≤(Z/p)*, of order six, L=Q(ζ)^H, and η=Σ_(h∈H) ζ^h. Let C be the p×p circulant with those three offsets. Then, as finite abelian groups,
```
coker_Z(C) ≅ Z/3 ⊕ ( O_L/(3+η) )^3 .
```
In particular det(C)=3 Norm_(L/Q)(3+η)^3, the 3-primary part is exactly Z/3, and every other torsion prime is a quadratic residue modulo p. Thus p itself is a unit prime for the chart, and 2 can occur only for p≡7 mod 24, not p≡19 mod 24. This residue test is necessary, not sufficient. For larger Paley fields in Littlewood's construction repeat the result on each connected overlap block; this is a theorem for the specified pair, not for all tilings of every tournament.

## Proof

Write f(X)=1+X+X^r. For any nontrivial pth root z, the product f(z)f(z^−1) equals 3+Σ_(h∈H) z^h, since the six nonzero differences of {0,1,r} are ±1, ±r, ±(r−1), exactly H. Also f(z^r)=z^r f(z^−1); hence f(z^(r²))=z^−1 f(z). Over the complex numbers f and its conjugate are nonzero: a vanishing sum of three unit vectors including 1 would require nontrivial cube roots. The product above is positive at each real embedding of L.

Work at any rational prime ℓ≠p and pass to an unramified extension of Z_ℓ containing all pth roots. Since p is invertible the finite Fourier transform diagonalizes C with integral change-of-basis matrices in that ring. Extending an unramified discrete valuation ring preserves the multiplicities of its Smith exponents. The trivial Fourier value is 3. Among the nontrivial values, multiplication of exponents by r² gives constant valuation on each triple. Conjugation exchanges the two triples in each H orbit. They cannot both be nonunits. Indeed if both f(z) and f(z^−1) vanished in the residue field, put x=z and y=z^r there. The equations 1+x+y=0 and xy+x+y=0 force xy=1, and then x²+x+1=0. The reduced root x has order p, which makes this impossible, even in characteristic three.

It follows that on each H orbit the positive valuation of 3+Σ_(h∈H) z^h, if any, occurs exactly three times among the entries for C. The embeddings of L are indexed by these H orbits. Its integer ring at ℓ is unramified and splits into one copy of the enlarged valuation ring per embedding, so this is exactly the prime-local Smith law of the stated abelian group. At ℓ=p the circulant is a unit since X^p−1=(X−1)^p modulo p and f(1)=3. On the cyclotomic side 3+η≡9 at the prime above p, so no p-factor occurs there either. These local statements give the integral abelian-group isomorphism; the positive determinant formula also follows by multiplying all Fourier values.

If ℓ has even multiplicative order modulo p, some Frobenius power sends z to z^−1 in the residue field. A zero of f would then also be a zero on the opposite triple, which was excluded. Since p−1≡6 mod 12 has exactly one factor of 2, odd order is equivalent to being a quadratic residue. Quadratic reciprocity gives (3/p)=−1 for p≡7 mod12, so only the separate constant entry contributes 3.

## Small integer checks and scope

At p=7, O_L=Z, η=−1, and the Fano block has cokernel Z/3 ⊕ (Z/2)^3. At p=19 the period quotient is Z/7; at p=31 it is (Z/5)^2; these give different exact integer ambiguity groups even though all blocks have the same three-offset construction. The cyclotomic quotient does not reconstruct the unmarked tournament, and its Smith factors are not Littlewood's real singular values.

The replay constructs the small multiplication matrix independently. The nontrivial powers ζ^a form an integral basis of Z[ζ] (replace 1 in the usual basis by ζ^(p−1)=−1−…−ζ^(p−2)). Invariants under H therefore have the orbit-sum basis. Multiply 3+η by each orbit sum by adding residues; the coefficient of ζ^0 subtracts from every orbit coefficient. Exact Bareiss determinants and local eliminations compare this small matrix to the original circulant: eight determinants, 18 integral local spectra, and 60 unit/rank controls.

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
let spectra=0,dets=0,unitChecks=0;
for(const p of [7,19,31,43,67,79,103,127]){
 const r=root(p),A=circ(p,r),B=periodMatrix(p,r),D=det(A),G=det(B);
 if(D!==3n*G**3n || G<=0n)throw Error("determinant");dets++;
 for(const [l,z] of factor(D)){
  const small=smith(B,l,z+1).filter(x=>x>0);
  const big=smith(A,l,z+1).filter(x=>x>0);
  const expect=small.flatMap(e=>[e,e,e]).concat(l===3n?[1]:[]).sort((x,y)=>x-y);
  if(String(expect)!==String(big))throw Error("Smith");
  if(small.length && power(Number(l%BigInt(p)),(p-1)/2,p)!==1)throw Error("nonresidue");
  spectra++;
 }
 for(const l of [2,3,5,7,11,13,17,19,23,29,31,37,43,47])
  if(l===p || power(l%p,(p-1)/2,p)!==1){
   const d=smith(A,BigInt(l),1).filter(x=>x>0).length;
   if(d!==(l===3?1:0))throw Error("rank");
   unitChecks++;
  }
}
console.log({dets,spectra,unitChecks});
```
