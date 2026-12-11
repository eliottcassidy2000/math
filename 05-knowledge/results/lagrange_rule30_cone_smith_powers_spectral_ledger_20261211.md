# All Smith powers of an opposed tournament cone are read by its spectrum

**Result.** Let A be the integral skew-adjacency matrix of any finite [guarded Rule 30 opposed cone](lagrange_rule30_nested_rigid_tournament_cone_20261211.md), or more generally any odd skew integer matrix of corank one with a unimodular principal maximal minor. Let v be its primitive kernel vector and S=vᵀv. Then:

* The Smith form of A itself is all units and a zero. The torsion in coker(A²) is the single cyclic group Z/SZ.
* Every further power adds one successive cyclic layer of order S to the torsion. Its total order at A^k is S^(k−1), but the torsion need not itself be cyclic.
* The characteristic polynomial of A determines **every** Smith form of A^k in this class, not just the torsion order. In particular the [ordinary nonisomorphic cone pair with matching spectra](lagrange_rule30_cone_spectral_ledger_collisions_20261211.md) remains indistinguishable even by the full Smith-power sequence. The conclusions do not apply to arbitrary integer matrices without the maximal-minor hypothesis.

For an explicit odd-prime formula, let F(z)=det(zI−A)/z and suppose v_p(S)=1. Let d be the vanishing order of F mod p at z=0. For k−1=ad+b, 0≤b<d, the nontrivial block of the p-adic Smith list for A^k has d−b entries a and b entries a+1 (exponents may be zero). Add n−1−d unit entries and the single zero invariant. The first actual five-vertex single-seed Rule 30 board has attachment 111 and F=z⁴+10z²+5, so its 5-adic exponents distribute one step at a time across four slots. In all guarded cones S is odd, so every power has only units and the zero invariant over Z₂.

## The integral layer

Put L=Z^n and I=A L. From the unimodular maximal minor, I is primitive in L. Skewness gives I=ker(vᵀ:L→Z), because both are primitive lattices of the same rational subspace. The primitive vector v generates ker A. For k≥1,
```
A^k L / A^(k+1)L ≅ L/(A L + Z v) ≅ Z/SZ.
```
The first isomorphism uses preimages under A^k: its kernel is the same as ker A, since over the reals skew A has no generalized zero eigenvectors. For the second, vᵀ is surjective, kills I, and sends v to S. Every A^k L has saturation I, so torsion in coker(A^k) is I/A^k L. This proves the cyclic layers, the A² claim, and the total order.

Also F(0)=S. One route is the adjugate of −A: for odd n its maximal principal minors are squares, the adjugate has column and row kernels spanned by v, and the specified unit minor sets the scalar in vvᵀ to one (that coordinate of v must have absolute value one). The coefficient of z in det(zI−A) is the trace of that adjugate. For the cone, use [persistence of the marked kernel](https://github.com/eliottcassidy2000/math/commit/25645d203f3a6e40fc3252a2ea6aba26ad7f5674): v has a center 1 and all other entries paired, so S is odd.

## Local cyclic reduction explains the full sequence

Fix a prime p, and write F=f g over Z_p[z] by the coprime Hensel factorization with f mod p=z^d and g mod p nonzero at 0. (Take f=1 if d=0.) On L⊗Z_p, the coprime factors zf and g of the characteristic polynomial split the operator into two invariant summands: a block with characteristic polynomial zf and one with characteristic polynomial g. This follows from Bézout and Cayley–Hamilton; the characteristic factors on the summands are identified by their reductions, then Hensel uniqueness. On the second summand A is invertible and contributes no torsion to any power.

The first summand reduces mod p to a nilpotent map. The unimodular minor guarantees that the full A mod p has nullity exactly one, so the local nilpotent block is a **single** Jordan block. Lift a cyclic vector; its iterates under A form an integral basis because their determinant is nonzero mod p. Thus the zero-primary summand is Z_p[z]/(zf) with A acting by multiplication by z. Its quotient by the image of A^k is
```
Z_p[z]/(zf,z^k) ≅ Z_p ⊕ Z_p[z]/(f,z^(k−1))
```
as a Z_p module, by taking the constant coefficient separately and dividing the positive-degree terms by z. This is a direct recipe using F alone. For d=0 the second summand of this displayed group is zero. Local lists determine the global Smith form by sorting at each prime and multiplying prime powers in corresponding positions.

If v_p(S)=1 then f is Eisenstein: its other lower coefficients are multiples of p and g(0) is a unit. Consequently Z_p[z]/(f) is the ring of integers of a totally ramified extension, with z a uniformizer and p a unit times z^d. Equivalently, its z-adic filtration has d one-dimensional steps between the lattice and p times the lattice. For b<d, multiplication by z^b has b Smith factors p and d−b unit factors, since its quotient has length b and is killed by p. Multiplying by p^a gives the explicit formula. For the seven-vertex spectral collision F=z⁶+21z⁴+99z²+71, d=2 at 71; its torsion order is 71^(k−1) with the two exponents floor((k−1)/2) and ceil((k−1)/2). At k=3 it is already noncyclic.

## Exact matrix replay

This checks 70 powers in five cone boards by elimination over Z/p⁹Z, including the 5-adic four-slot lift in a seven-vertex matrix with a unit block, the six-slot lift at 7, the spectral collision at 71, and 2-adic primitivity for all tested powers. The modular computation truncates valuations at 9; the proof has no such cap.
```javascript
const base=[[0n,-1n,1n],[1n,0n,1n],[-1n,-1n,0n]];
function grow(A,row){
 const s=[...row].map(x=>x==="1"?1n:-1n);
 return [...A.map((r,i)=>[...r,-s[i],s[i]]),[...s,0n,1n],[...s.map(x=>-x),-1n,0n]];
}
const mod=(a,M)=>(a%M+M)%M;
function inv(a,M){let b=M,u=1n,v=0n;while(b){const q=a/b;[a,b]=[b,a-q*b];[u,v]=[v,u-q*v];}
 if(a!==1n)throw Error("unit");return mod(u,M);}
function prod(A,B,M){return A.map(r=>B[0].map((_,j)=>mod(r.reduce((s,x,k)=>s+x*B[k][j],0n),M)));}
function vals(A,p,R){
 const M=p**BigInt(R),B=A.map(r=>r.map(x=>mod(x,M))),n=A.length;
 function val(x){if(x===0n)return R;let e=0;while(x%p===0n){x/=p;e++;}return e;}
 const ans=[];
 for(let t=0;t<n;t++){
  let e=R,I=t,J=t;
  for(let i=t;i<n;i++)for(let j=t;j<n;j++){const z=val(B[i][j]);if(z<e){e=z;I=i;J=j;}}
  ans.push(e);if(e===R)continue;
  [B[t],B[I]]=[B[I],B[t]];
  for(const row of B)[row[t],row[J]]=[row[J],row[t]];
  const d=p**BigInt(e),u=inv(B[t][t]/d,M);
  for(let j=t;j<n;j++)B[t][j]=mod(B[t][j]*u,M);
  for(let i=t+1;i<n;i++){const c=B[i][t]/d;for(let j=t;j<n;j++)B[i][j]=mod(B[i][j]-c*B[t][j],M);}
 }
 return ans;
}
let checked=0;
for(const [rows,p,d] of [[["111"],5n,4],[["111","10011"],5n,4],[["111","11111"],7n,6],[["011","01011"],71n,2],[["011","00111"],71n,2]]){
 const A=rows.reduce(grow,base),n=A.length,R=9;
 const M=p**BigInt(R);let B=A;
 for(let k=1;k<=14;k++){
  const q=Math.floor((k-1)/d),b=(k-1)%d;
  const expected=[...Array(n-1-d).fill(0),...Array(d-b).fill(q),...Array(b).fill(q+1),R];
  if(vals(B,p,R).join()!==expected.join())throw Error([rows,k,"odd"]);
  const mod2=2n**BigInt(R);let C=A;for(let s=1;s<k;s++)C=prod(C,A,mod2);
  if(vals(C,2n,R).join()!==[...Array(n-1).fill(0),R].join())throw Error([rows,k,"two"]);
  B=prod(B,A,M);checked++;
 }
}
console.log(checked);
```

## Archive connections

* [The stationary wedge Smith reflection](https://github.com/eliottcassidy2000/math/commit/e32da8a81970d909585feb9c838b778430d55701) made it natural to compare full invariant-factor spectra, not just total determinants. Here the wedge's prime 2 has no torsion at all, and the spread at odd primes comes instead from a local cyclic polynomial.
* [Bounded-depth CRT trees](https://app.slack.com/archives/C0CR5PHT4LR/p1796966759343089) separate prime-coordinate data before recombination. This proof similarly splits into local coordinates, but it needs the actual local integral module, not only congruence overlap counts.
* [Clebsch marked symmetry](https://github.com/eliottcassidy2000/math/commit/fb17d652943d93d72256ee02703ba0429b747725) exhibits a structural loss even after retaining several nested readouts. The cone's entire Smith sequence is still a spectral readout; ordinary orientation data can distinguish more.
