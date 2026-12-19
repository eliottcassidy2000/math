# Joint congruence Gram spectra: the missing matrix is the Gram of the normals

This abstracts the [cyclic corner intersection](https://github.com/eliottcassidy2000/abstract-structures/blob/3831eef45f3963e1289a46cc123e88195da3f806/research/riemann-cyclic-interval-corner-intersection-gram.md) and complements the index-only overlap record. It is a statement in integral lattice geometry, not an absolute-shtuka construction.

Let V=Z^n with its unimodular dot product. Choose marked normals r_1,...,r_s and positive moduli m_i such that x↦(r_i·x mod m_i)_i is onto. Let L be its kernel, D=diag(m_i), and Q=(r_i·r_j). Then the discriminant group L*/L, hence the nonunit Smith factors of the restricted Gram form, has presentation
```
[ D  -Q ]
[ 0   D ].
```
Proof: V/L has the s marked cyclic quotient generators; choose lifts e_i. The rational normals r_i/m_i belong to L*. Together with V they generate L*: modulo V they are the full character dual of V/L, using ambient unimodularity. The relations are m_i e_i=0 modulo L and m_j (r_j/m_j)=r_j with coordinate column Q_(·j) in V/L. The presented group has order (product m_i)^2, which equals the Gram discriminant, so no hidden relations remain. Only Q modulo the indicated relations is needed.

## Equal depths
At a prime p where every m_i has valuation a, diagonalize Q over Z_p and use the same basis changes in the matching blocks to preserve the scalar p^a diagonal. A normal-Gram exponent k contributes the two joint exponents
```
min(k,a), 2a−min(k,a).
```
Discard units and then pad to ambient rank n. In particular a nonsingular normal Gram mod p gives one p^(2a) per congruence; isotropic overlap can instead split a squared factor. Example: in Z³ compare normals (1,0,0),(0,1,0) with (1,0,0),(1,1,1), both with modulus 2^a. In each pair the two single tests have the same Gram lists (1,1,2^(2a)), and the ambient intersection quotient is (Z/2^a)^2. The first joint Gram has binary exponents (0,2a,2a), the second (1,2a−1,2a), because the second normal Gram has determinant 2. The joint effect is invisible to both singleton Gram lists and to the ambient-index ledger.

## Two unequal depths
Write a≤b for the two modulus valuations and u,v,w for the valuations of Q_11,Q_12,Q_22; let q=v_p(det Q) and allow infinity at zero. The valuations of the determinantal divisors of the presentation are
```
D_1 = min(a,u,v,w)
D_2 = min(2a,a+v,a+w,b+u,q)
D_3 = min(2a+b,2b+u,a+b+v,2a+w)
D_4 = 2(a+b).
```
The second line enumerates nonzero 2×2 minors up to duplicates or terms with no smaller valuation. The third uses the adjugate: the inverse has diagonal blocks D^(-1) and upper-right D^(-1)QD^(-1). Successive differences give the joint local Smith exponents.

## Replay
The program checks 4,000 unequal-depth comparisons against all direct Gram minors of explicit four-dimensional kernel bases, across p=2,3,5,7 and depths 1 through 4.
```js
function comb(n,k,start=0){
 if(!k)return [[]];const out=[];for(let i=start;i<=n-k;i++)for(const a of comb(n,k-1,i+1))out.push([i,...a]);return out;
}
function det(A){
 if(!A.length)return 1n;return A[0].reduce((x,a,i)=>x+(i%2?-1n:1n)*a*det(A.slice(1).map(r=>r.filter((_,j)=>i!==j))),0n);
}
function vp(x,p){if(!x)return Infinity;let v=0;while(x%p===0n){x/=p;v++}return v}
function vals(M,p){
 const d=[0];for(let k=1;k<=M.length;k++){
  let x=Infinity;for(const I of comb(M.length,k)) for(const J of comb(M.length,k))x=Math.min(x,vp(det(I.map(i=>J.map(j=>M[i][j]))),p));d.push(x);
 }
 return d.slice(1).map((x,i)=>x-d[i]);
}
function audit(){
 let t=0,seed=1033;
 const ran=()=>BigInt(((seed=Math.imul(seed,22695477)+1)>>>16)%17-8);
 for(const p of [2n,3n,5n,7n])for(let a=1;a<=4;a++)for(let b=a;b<=4;b++)for(let k=0;k<100;k++){
  const [u,v,w,z]=[ran(),ran(),ran(),ran()],m=p**BigInt(a),n=p**BigInt(b);
  const xx=1n+u*u+v*v, yy=1n+w*w+z*z, xy=u*w+v*z;
  const A=vp(xx,p),B=vp(xy,p),C=vp(yy,p),D=vp(xx*yy-xy*xy,p);
  const sums=[0,Math.min(a,A,B,C),Math.min(2*a,a+B,a+C,b+A,D),Math.min(2*a+b,2*b+A,a+b+B,2*a+C),2*(a+b)];
  const e=sums.slice(1).map((x,i)=>x-sums[i]);
  const J=[[m,0n,-u,-v],[0n,n,-w,-z],[0n,0n,1n,0n],[0n,0n,0n,1n]];
  const G=J.map((_,i)=>J.map((_,j)=>J.reduce((S,r)=>S+r[i]*r[j],0n)));
  if(vals(G,p).join()!=e.join())throw Error([p,a,b,u,v,w,z,e,vals(G,p)]);t++;
 }
 return t;
}
console.log(audit());
```
